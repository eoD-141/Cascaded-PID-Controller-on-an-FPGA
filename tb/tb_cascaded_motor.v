// tb_cascaded_motor.v
// Closed-loop, self-checking testbench for cascaded_motor_top.
//
// A fixed-point DC motor (dc_motor_plant) and a quadrature encoder model
// (encoder_model) close the loop around the RTL in real time. The plant
// advances one 25 us ZOH step per carrier half-period; each step is
// computed 64 clocks after a carrier peak or valley (after the duty
// reload) and its encoder edges finish long before the next sample.
//
// Scenarios (golden traces from sim/dc_motor_cascaded_pid.py):
//   0 step          theta_ref 0 -> 1 rev at 10 ms
//   1 disturbance   load torque step, 25 % of stall, at 20 ms
//   2 saturation    theta_ref 0 -> 20 rev, back-calculation anti-windup
//   3 saturation_off  same with anti-windup disabled (c_kt = 0)
//   4 live gain update  step, then new inner gains committed mid-run
// Checks: every logged sample of scenarios 0-3 must match the golden
// fixed-point model bit for bit; plus physical limits, invariants, and
// the register commit timing. Each scenario is logged to
// results/rtl_<name>.csv (raw Q8.16 integers, same columns as the
// golden_fixed CSVs) for sim/compare_csv.py.
// Ends with one "TEST PASSED" or "TEST FAILED (n errors)" line.
`timescale 1ns/1ps
`default_nettype none

module tb_cascaded_motor;
    localparam integer PW = 56;
    localparam integer NMAX = 8000;
    localparam integer CNT_LSB = 8;              // Q8.16 LSBs per encoder count

    reg clk = 1'b0;
    reg rst = 1'b1;
    always #10 clk = ~clk;                        // 50 MHz

    // ---------------- DUT ----------------
    reg  [5:0]  addr = 0;
    reg         wr = 0, rd = 0;
    reg  [31:0] wdata = 0;
    wire [31:0] rdata;
    wire        enc_a, enc_b;
    wire        pwm_hi, pwm_lo, pwm_dir;
    wire signed [23:0] theta_meas, omega_ref, omega_meas, u;
    wire signed [16:0] duty;
    wire        u_valid, stb_peak, stb_valley, stb_outer, enabled;

    cascaded_motor_top dut (
        .clk(clk), .rst(rst), .enc_a(enc_a), .enc_b(enc_b),
        .avs_address(addr), .avs_write(wr), .avs_writedata(wdata),
        .avs_read(rd), .avs_readdata(rdata),
        .pwm_hi(pwm_hi), .pwm_lo(pwm_lo), .pwm_dir(pwm_dir),
        .dbg_theta_meas(theta_meas), .dbg_omega_ref(omega_ref),
        .dbg_omega_meas(omega_meas), .dbg_u(u), .dbg_duty(duty),
        .dbg_u_valid(u_valid), .dbg_stb_peak(stb_peak), .dbg_stb_valley(stb_valley),
        .dbg_stb_outer(stb_outer), .dbg_enable(enabled));

    // ---------------- plant + encoder ----------------
    reg                 plant_rst = 1'b1;
    reg                 plant_step = 1'b0;
    reg  signed [PW-1:0] t_load = 0;
    wire signed [PW-1:0] x_i, x_w, x_th;
    wire signed [31:0]  plant_count, enc_pos;
    wire                enc_settled;
    dc_motor_plant u_plant (.clk(clk), .rst(plant_rst), .step(plant_step), .duty(duty),
                            .t_load(t_load), .x_i(x_i), .x_w(x_w), .x_th(x_th),
                            .count(plant_count));
    encoder_model u_enc (.clk(clk), .rst(plant_rst), .target(plant_count),
                         .a(enc_a), .b(enc_b), .position(enc_pos), .settled(enc_settled));

    // ---------------- scenario data ----------------
    reg [PW-1:0] cfg [0:7];
    reg [31:0]   gold [0:6*NMAX-1];
    integer n_samp, k_ref, k_load, aw_off;
    reg signed [23:0] th_ref1, th_ref0;
    reg signed [PW-1:0] tload_q;

    integer errors = 0, sc_errors, mism;
    integer scen;
    integer fd;

    // ---------------- Avalon helpers ----------------
    task wreg;
        input [5:0] a;
        input [31:0] d;
        begin
            @(negedge clk); addr = a; wdata = d; wr = 1'b1;
            @(negedge clk); wr = 1'b0;
        end
    endtask
    task rreg;
        input  [5:0]  a;
        output [31:0] d;
        begin
            @(negedge clk); addr = a; rd = 1'b1;
            @(negedge clk); rd = 1'b0; d = rdata;
        end
    endtask

    task fail;
        input [8*64-1:0] msg;
        begin
            errors = errors + 1; sc_errors = sc_errors + 1;
            if (sc_errors < 12) $display("  FAIL [%0d] %0s", scen, msg);
        end
    endtask

    // ---------------- plant scheduling ----------------
    // run_loop goes high right after the first stb_outer following enable;
    // that stb_outer is sample 0 and comes 1 clock after its carrier peak.
    // A plant step is issued 64 clocks after every carrier extremum (for
    // sample 0's peak, 63 clocks after run_loop rises). This is after the
    // duty reload at a valley and after the samples taken at peak+1
    // (outer) and peak+17 (vel_est), and the encoder edges it causes end
    // long before the next extremum.
    reg     run_loop = 1'b0;
    reg     run_q = 1'b0;
    reg     ref_done = 1'b0, gain_done = 1'b0;
    integer step_n = 0;              // plant steps issued
    integer dly = -1;
    always @(posedge clk) begin
        plant_step <= 1'b0;
        run_q      <= run_loop;
        if (!run_loop) begin
            dly    <= -1;
            step_n <= 0;
        end else begin
            if (!run_q)                     dly <= 62;
            else if (stb_peak || stb_valley) dly <= 63;
            else if (dly > 0)               dly <= dly - 1;
            else if (dly == 0) begin
                plant_step <= 1'b1;
                dly        <= -1;
                step_n     <= step_n + 1;
            end
        end
    end
    // load torque for the interval the plant is about to integrate. The
    // step pulse reaches the plant one clock after step_n was incremented,
    // so the interval index is step_n - 1 (4 intervals per inner sample).
    always @* t_load = (run_loop && step_n - 1 >= 4 * k_load) ? tload_q : {PW{1'b0}};

    // ---------------- sampling, logging, checking ----------------
    integer k = 0;                   // inner sample index
    reg signed [23:0] s_th_ref;
    integer pk_omega_meas, pk_theta, min_theta, max_abs_err, last_err;
    integer pk_omega_ref;
    reg     check_gold;

    // log one row per inner sample, one clock after u_valid so the
    // pending duty is visible
    reg u_valid_d = 1'b0;
    always @(posedge clk) u_valid_d <= u_valid & run_loop;

    always @(posedge clk) begin
        if (u_valid_d && k < n_samp) begin : sample
            reg signed [31:0] g0, g1, g2, g3, g4, g5;
            reg signed [16:0] dp;
            integer err_cnt;
            dp = dut.u_pwm.duty_pend;
            s_th_ref = dut.u_regs.theta_ref;
            if (fd != 0)
                $fwrite(fd, "%0d,%0d,%0d,%0d,%0d,%0d,%0d\n", k * 100, s_th_ref,
                        theta_meas, omega_ref, omega_meas, u, dp);
            if (check_gold) begin
                g0 = gold[6*k]; g1 = gold[6*k+1]; g2 = gold[6*k+2];
                g3 = gold[6*k+3]; g4 = gold[6*k+4]; g5 = gold[6*k+5];
                if (s_th_ref !== g0[23:0] || theta_meas !== g1[23:0] || omega_ref !== g2[23:0] ||
                    omega_meas !== g3[23:0] || u !== g4[23:0] || dp !== g5[16:0]) begin
                    mism = mism + 1;
                    if (mism <= 3)
                        $display("  MISMATCH [%0d] k=%0d rtl(th_ref %0d th %0d wr %0d w %0d u %0d d %0d) gold(%0d %0d %0d %0d %0d %0d)",
                                 scen, k, s_th_ref, theta_meas, omega_ref, omega_meas, u, dp,
                                 g0, g1, g2, g3, g4, g5);
                end
            end
            // invariants
            if (u > dut.u_regs.v_max || u < -dut.u_regs.v_max) fail("|u| > V_MAX");
            if (omega_ref > dut.u_regs.omega_max || omega_ref < -dut.u_regs.omega_max)
                fail("|omega_ref| > OMEGA_MAX");
            if ((^{theta_meas, omega_ref, omega_meas, u, dp}) === 1'bx) fail("X on a datapath output");
            // statistics
            err_cnt = (theta_meas - s_th_ref) / CNT_LSB;
            last_err = err_cnt;
            if ((err_cnt < 0 ? -err_cnt : err_cnt) > max_abs_err) max_abs_err = (err_cnt < 0 ? -err_cnt : err_cnt);
            if (omega_meas > pk_omega_meas) pk_omega_meas = omega_meas;
            if (omega_ref > pk_omega_ref) pk_omega_ref = omega_ref;
            if (theta_meas > pk_theta) pk_theta = theta_meas;
            if (theta_meas < min_theta) min_theta = theta_meas;
            k = k + 1;
        end
    end


    // ---------------- one scenario ----------------
    task load_scenario;
        input integer idx;
        begin
            case (idx)
                0: begin $readmemh("sim/hex/closed_step_cfg.hex", cfg);           $readmemh("sim/hex/closed_step.hex", gold); end
                1: begin $readmemh("sim/hex/closed_disturbance_cfg.hex", cfg);    $readmemh("sim/hex/closed_disturbance.hex", gold); end
                2: begin $readmemh("sim/hex/closed_saturation_cfg.hex", cfg);     $readmemh("sim/hex/closed_saturation.hex", gold); end
                3: begin $readmemh("sim/hex/closed_saturation_off_cfg.hex", cfg); $readmemh("sim/hex/closed_saturation_off.hex", gold); end
                default: begin $readmemh("sim/hex/closed_step_cfg.hex", cfg);     $readmemh("sim/hex/closed_step.hex", gold); end
            endcase
            n_samp  = cfg[0];
            k_ref   = cfg[1];
            th_ref1 = cfg[2][23:0];
            k_load  = cfg[3];
            tload_q = cfg[4];
            aw_off  = cfg[5];
            th_ref0 = cfg[6][23:0];
        end
    endtask

    task open_log;
        input integer idx;
        begin
            case (idx)
                0: fd = $fopen("results/rtl_step.csv", "w");
                1: fd = $fopen("results/rtl_disturbance.csv", "w");
                2: fd = $fopen("results/rtl_saturation.csv", "w");
                3: fd = $fopen("results/rtl_saturation_off.csv", "w");
                default: fd = $fopen("results/rtl_live_gain.csv", "w");
            endcase
            if (fd != 0) $fwrite(fd, "t_us,theta_ref,theta_meas,omega_ref,omega_meas,u_pwm,duty\n");
        end
    endtask

    integer i, inner_seen, commit_k, commit_cycle_ok;
    reg [31:0] d;
    reg signed [23:0] i_pr_before;
    integer peak_on, peak_off;

    task run_scenario;
        input integer idx;
        begin
            scen = idx;
            sc_errors = 0; mism = 0;
            load_scenario(idx);
            check_gold = (idx <= 3);
            if (idx == 4) begin n_samp = 3000; end
            open_log(idx);
            // full reset of DUT, plant and encoder
            run_loop = 1'b0;
            rst = 1'b1; plant_rst = 1'b1;
            repeat (5) @(posedge clk);
            rst = 1'b0; plant_rst = 1'b0;
            k = 0;
            pk_omega_meas = -(1 << 30); pk_omega_ref = -(1 << 30);
            pk_theta = -(1 << 30); min_theta = (1 << 30); max_abs_err = 0; last_err = 0;
            // idle check: disabled outputs stay off for 2 ms
            for (i = 0; i < 100000; i = i + 1) begin
                @(negedge clk);
                if (pwm_hi !== 1'b0 || pwm_lo !== 1'b0) begin fail("PWM active while disabled"); i = 100000; end
            end
            if (u !== 24'sd0) fail("u not zero while disabled");
            // configuration
            wreg(6'h02, {{8{th_ref0[23]}}, th_ref0});
            if (aw_off) begin
                wreg(6'h15, 32'd0);          // outer c_kt
                wreg(6'h25, 32'd0);          // inner c_kt
                wreg(6'h00, 32'h2);          // commit (still disabled)
                d = 32'h2;
                while (d[1]) rreg(6'h00, d);
            end
            // enable so that the next strobe is an outer sample: wait for
            // stb_outer, then the 10 inner strobes of that outer period
            @(posedge clk); while (!stb_outer) @(posedge clk);
            inner_seen = 0;
            while (inner_seen < 10) begin
                @(posedge clk);
                if (dut.u_rate.stb_inner) inner_seen = inner_seen + 1;
            end
            repeat (40) @(posedge clk);
            wreg(6'h00, 32'h1);
            @(posedge clk); while (!stb_outer) @(posedge clk);
            run_loop = 1'b1;                 // this stb_outer is sample 0
            // drive the run (the setpoint step is written right after
            // sample k_ref-1 is logged, so the outer loop reads it at
            // sample k_ref, which is an outer sample)
            while (k < n_samp) begin
                @(negedge clk);
                if (k == k_ref && !ref_done) begin
                    ref_done = 1'b1;
                    wreg(6'h02, {{8{th_ref1[23]}}, th_ref1});
                end
                if (idx == 4 && k == 1500 && !gain_done) begin
                    gain_done = 1'b1;
                    i_pr_before = dut.u_regs.i_pr;
                    wreg(6'h20, i_pr_before + (i_pr_before >>> 2));   // inner c_pr x1.25
                    wreg(6'h21, i_pr_before + (i_pr_before >>> 2));   // inner c_py x1.25
                    wreg(6'h00, 32'h3);
                    commit_k = k;
                end
            end
            run_loop = 1'b0;
            ref_done = 1'b0; gain_done = 1'b0;
            if (fd != 0) $fclose(fd);
            rreg(6'h01, d);
            if (d[2] || d[3]) fail("ovf status set");
            if (d[4])         fail("encoder err status set");
            if (check_gold && mism != 0) begin
                errors = errors + 1;
                $display("  FAIL [%0d] %0d of %0d samples differ from the golden model", idx, mism, n_samp);
            end
        end
    endtask


    // commit timing for scenario 4: the active gain must change exactly on a
    // stb_outer cycle, and not before the commit
    reg signed [23:0] i_pr_q;
    reg               stb_outer_q;
    always @(posedge clk) begin
        i_pr_q      <= dut.u_regs.i_pr;
        stb_outer_q <= stb_outer;
        if (!rst && scen == 4 && run_loop && i_pr_q !== dut.u_regs.i_pr) begin
            if (!stb_outer_q) begin errors = errors + 1; $display("  FAIL [4] gains changed outside stb_outer"); end
            if (!gain_done)   begin errors = errors + 1; $display("  FAIL [4] gains changed before commit"); end
            commit_cycle_ok = 1;
        end
    end

    // ---------------- main ----------------
    integer e_before, only;
    initial begin
        fd = 0;
        commit_cycle_ok = 0;
        // +SCEN=<n> runs only scenario n (0-4); default runs all five
        if (!$value$plusargs("SCEN=%d", only)) only = -1;
        for (scen = 0; scen < 5; scen = scen + 1) if (only < 0 || only == scen) begin
            e_before = errors;
            run_scenario(scen);
            case (scen)
                0: begin
                    if (pk_theta > 24'sd65536 + 24'sd1311) fail("step overshoot > 2 %");
                    if (last_err > 2 || last_err < -2) fail("step final error > 2 counts");
                    $display("step: peak theta %0d (Q8.16), final error %0d counts", pk_theta, last_err);
                end
                1: begin
                    if (max_abs_err > 250) fail("disturbance peak deviation > 250 counts");
                    if (last_err > 1 || last_err < -1) fail("disturbance final error > 1 count");
                    $display("disturbance: peak deviation %0d counts, final error %0d counts", max_abs_err, last_err);
                end
                2: begin
                    peak_on = pk_omega_meas;
                    if (pk_omega_ref != dut.u_regs.omega_max) fail("omega_ref never reached OMEGA_MAX");
                    if (last_err > 2 || last_err < -2) fail("saturation final error > 2 counts");
                    $display("saturation (anti-windup on): peak omega_meas %0d (Q8.16), final error %0d counts", peak_on, last_err);
                end
                3: begin
                    peak_off = pk_omega_meas;
                    if (only < 0 && peak_off <= peak_on) fail("anti-windup off did not overshoot more");
                    $display("saturation (anti-windup off): peak omega_meas %0d (Q8.16)", peak_off);
                end
                4: begin
                    if (!commit_cycle_ok) fail("committed gains never applied");
                    if (last_err > 2 || last_err < -2) fail("live update final error > 2 counts");
                    $display("live gain update: applied on stb_outer, final error %0d counts", last_err);
                end
            endcase
            $display("scenario %0d: %0s", scen, (errors == e_before) ? "PASS" : "FAIL");
        end
        if (errors == 0) $display("TEST PASSED tb_cascaded_motor");
        else             $display("TEST FAILED tb_cascaded_motor (%0d errors)", errors);
        $finish;
    end
endmodule

`default_nettype wire

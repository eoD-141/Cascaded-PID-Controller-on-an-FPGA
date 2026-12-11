// tb_pwm_gen.v
// Part A: u -> duty conversion, bit-exact against sim/hex/pwmvec.hex.
// Part B: a small carrier (HALF = 50, DEADTIME = 3) checks on-time per
//         period, dead time, direction, and that new duties load only at
//         the carrier valley.
`timescale 1ns/1ps
`default_nettype none

module tb_pwm_gen;
    localparam integer N = 3000;
    reg clk = 1'b0;
    reg rst = 1'b1;
    always #10 clk = ~clk;
    integer errors = 0;

    // ---------------- Part A: default parameters ----------------
    reg  [31:0] mem [0:2*N-1];
    reg  signed [23:0] ua = 0;
    wire signed [16:0] da;
    wire ha, la, dra;
    pwm_gen dut_a (.clk(clk), .rst(rst), .en(1'b1), .carrier(16'd0), .stb_valley(1'b0),
                   .u(ua), .u_valid(1'b0), .duty_act(da), .pwm_hi(ha), .pwm_lo(la), .dir(dra));

    // ---------------- Part B: small carrier ----------------
    localparam integer H = 50, DT = 3;
    wire [15:0] car;
    wire up, pk, va, so, si;
    rate_gen #(.HALF(H), .INNER_DIV(1), .OUTER_DIV(1), .PHASE(1))
        rg (.clk(clk), .rst(rst), .en(1'b1), .carrier(car), .carrier_up(up),
            .stb_peak(pk), .stb_valley(va), .stb_outer(so), .stb_inner(si));
    reg  signed [23:0] ub = 0;
    reg  uv = 1'b0;
    wire signed [16:0] db;
    wire hb, lb, drb;
    pwm_gen #(.HALF(H), .K_PWM(1067), .DEADTIME(DT))
        dut_b (.clk(clk), .rst(rst), .en(1'b1), .carrier(car), .stb_valley(va),
               .u(ub), .u_valid(uv), .duty_act(db), .pwm_hi(hb), .pwm_lo(lb), .dir(drb));

    integer i, k;
    reg signed [31:0] expd;
    integer hi_cnt, lo_cnt;
    reg signed [16:0] d_prev;

    // duty_act may only change on the clock after a valley strobe
    reg va_d = 1'b0;
    always @(posedge clk) begin
        va_d <= va;
        if (!rst && db !== d_prev && !va_d) begin
            errors = errors + 1;
            $display("FAIL: duty_act changed outside the valley");
        end
        d_prev <= db;
        if (hb && lb) begin
            errors = errors + 1;
            $display("FAIL: pwm_hi and pwm_lo both on");
        end
    end

    task one_period;     // count hi/lo clocks over one full carrier period
        begin
            @(posedge clk); while (!va) @(posedge clk);
            @(posedge clk); while (!va) @(posedge clk);   // skip the loading period
            hi_cnt = 0; lo_cnt = 0;
            for (k = 0; k < 2 * H; k = k + 1) begin
                @(posedge clk);
                if (hb) hi_cnt = hi_cnt + 1;
                if (lb) lo_cnt = lo_cnt + 1;
            end
        end
    endtask

    integer mag, exp_hi, exp_lo;
    initial begin
        d_prev = 0;
        $readmemh("sim/hex/pwmvec.hex", mem);
        for (i = 0; i < N; i = i + 1) begin
            ua = mem[2 * i];
            #1;
            expd = mem[2 * i + 1];
            if (dut_a.d_clamp !== expd[16:0]) begin
                errors = errors + 1;
                if (errors < 10) $display("FAIL A %0d: u=%0d duty=%0d expected %0d",
                                          i, ua, dut_a.d_clamp, expd);
            end
        end
        repeat (3) @(posedge clk);
        rst = 1'b0;
        // sweep u from -13 V to +13 V (beyond the 12 V bus, so it clamps)
        for (i = -13; i <= 13; i = i + 2) begin
            @(negedge clk);
            while (!pk) @(negedge clk);
            ub = i * 65536; uv = 1'b1;
            @(negedge clk) uv = 1'b0;
            one_period;
            mag = (db < 0) ? -db : db;
            exp_hi = (2 * mag > DT) ? 2 * mag - DT : 0;
            exp_lo = (2 * (H - mag) > DT) ? 2 * (H - mag) - DT : 0;
            if (mag == H) begin exp_hi = 2 * H; exp_lo = 0; end   // no edges
            if (mag == 0) begin exp_hi = 0; exp_lo = 2 * H; end
            if (hi_cnt != exp_hi || lo_cnt != exp_lo || drb !== (db < 0)) begin
                errors = errors + 1;
                $display("FAIL B u=%0d V duty=%0d hi=%0d (exp %0d) lo=%0d (exp %0d)",
                         i, db, hi_cnt, exp_hi, lo_cnt, exp_lo);
            end
            if ((i >= 12 || i <= -12) && mag != H) begin
                errors = errors + 1;
                $display("FAIL B: %0d V did not clamp to full duty", i);
            end
        end
        if (errors == 0) $display("TEST PASSED tb_pwm_gen");
        else             $display("TEST FAILED tb_pwm_gen (%0d errors)", errors);
        $finish;
    end
endmodule

`default_nettype wire

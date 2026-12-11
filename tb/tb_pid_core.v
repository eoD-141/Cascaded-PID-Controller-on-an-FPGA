// tb_pid_core.v
// Bit-exact check of pid_core against the golden model's vector sets
// (sim/hex/pidvec_<name>_cfg.hex and pidvec_<name>.hex):
//   cfg: c_pr c_py c_bi c_ad c_bd c_kt u_max aw_mode tustin n_steps
//   vec: n_steps x (r, y, u_expected, sat_expected)
// Also checks the start -> u_valid latency on every update.
`timescale 1ns/1ps
`default_nettype none

module tb_pid_core;
    localparam integer W = 24, NMAX = 2000, LATENCY = 11, NCASES = 6;
    reg clk = 1'b0;
    reg rst = 1'b1;
    always #10 clk = ~clk;

    reg [23:0] cfg [0:9];
    reg [23:0] vec [0:4*NMAX-1];

    reg  signed [W-1:0] r = 0, y = 0;
    reg  signed [W-1:0] c_pr = 0, c_py = 0, c_bi = 0, c_ad = 0, c_bd = 0, c_kt = 0, u_max = 0;
    reg                 aw = 1'b0, start = 1'b0, clr = 1'b0;

    // one core per integral method; the case's 'tustin' word picks which
    wire signed [W-1:0] u0, u1;
    wire uv0, uv1, b0, b1, s0, s1, o0, o1;
    pid_core #(.I_TUSTIN(0)) dut_be (
        .clk(clk), .rst(rst), .clr_state(clr), .start(start), .r(r), .y(y),
        .c_pr(c_pr), .c_py(c_py), .c_bi(c_bi), .c_ad(c_ad), .c_bd(c_bd), .c_kt(c_kt),
        .u_max(u_max), .aw_mode(aw), .u(u0), .u_valid(uv0), .busy(b0), .sat(s0), .ovf(o0));
    pid_core #(.I_TUSTIN(1)) dut_tu (
        .clk(clk), .rst(rst), .clr_state(clr), .start(start), .r(r), .y(y),
        .c_pr(c_pr), .c_py(c_py), .c_bi(c_bi), .c_ad(c_ad), .c_bd(c_bd), .c_kt(c_kt),
        .u_max(u_max), .aw_mode(aw), .u(u1), .u_valid(uv1), .busy(b1), .sat(s1), .ovf(o1));

    integer errors = 0, total = 0;
    integer c, i, n, lat;
    reg tus;
    reg signed [W-1:0] u_sel;
    reg uv_sel, s_sel, o_sel;

    task load_case;
        input integer idx;
        begin
            case (idx)
                0: begin $readmemh("sim/hex/pidvec_inner_be_bc_cfg.hex", cfg);     $readmemh("sim/hex/pidvec_inner_be_bc.hex", vec);     end
                1: begin $readmemh("sim/hex/pidvec_outer_be_cfg.hex", cfg);        $readmemh("sim/hex/pidvec_outer_be.hex", vec);        end
                2: begin $readmemh("sim/hex/pidvec_inner_kd_bc_cfg.hex", cfg);     $readmemh("sim/hex/pidvec_inner_kd_bc.hex", vec);     end
                3: begin $readmemh("sim/hex/pidvec_inner_kd_tustin_cfg.hex", cfg); $readmemh("sim/hex/pidvec_inner_kd_tustin.hex", vec); end
                4: begin $readmemh("sim/hex/pidvec_inner_clamp_cfg.hex", cfg);     $readmemh("sim/hex/pidvec_inner_clamp.hex", vec);     end
                default: begin $readmemh("sim/hex/pidvec_random_extreme_cfg.hex", cfg); $readmemh("sim/hex/pidvec_random_extreme.hex", vec); end
            endcase
        end
    endtask

    always @* begin
        u_sel  = tus ? u1  : u0;
        uv_sel = tus ? uv1 : uv0;
        s_sel  = tus ? s1  : s0;
        o_sel  = tus ? o1  : o0;
    end

    initial begin
        tus = 1'b0;
        repeat (3) @(posedge clk);
        rst = 1'b0;
        for (c = 0; c < NCASES; c = c + 1) begin
            load_case(c);
            c_pr = cfg[0]; c_py = cfg[1]; c_bi = cfg[2]; c_ad = cfg[3]; c_bd = cfg[4]; c_kt = cfg[5];
            u_max = cfg[6]; aw = cfg[7][0]; tus = cfg[8][0]; n = cfg[9];
            @(negedge clk) clr = 1'b1;
            @(negedge clk) clr = 1'b0;
            for (i = 0; i < n; i = i + 1) begin
                @(negedge clk);
                r = vec[4 * i]; y = vec[4 * i + 1]; start = 1'b1;
                @(negedge clk) start = 1'b0;
                lat = 1;
                while (!uv_sel) begin @(negedge clk); lat = lat + 1; end
                total = total + 1;
                if (u_sel !== vec[4 * i + 2] || s_sel !== vec[4 * i + 3][0] || lat != LATENCY) begin
                    errors = errors + 1;
                    if (errors < 15)
                        $display("FAIL case %0d step %0d: u=%0d exp %0d sat=%0b exp %0b latency=%0d",
                                 c, i, u_sel, $signed(vec[4 * i + 2]), s_sel, vec[4 * i + 3][0], lat);
                end
                while (b0 || b1) @(negedge clk);
            end
            if (o_sel) begin errors = errors + 1; $display("FAIL case %0d: ovf set", c); end
            $display("case %0d done (%0d steps, tustin=%0d, aw_mode=%0d)", c, n, tus, aw);
        end
        if (errors == 0) $display("TEST PASSED tb_pid_core (%0d updates bit-exact, latency %0d)", total, LATENCY);
        else             $display("TEST FAILED tb_pid_core (%0d errors of %0d)", errors, total);
        $finish;
    end
endmodule

`default_nettype wire

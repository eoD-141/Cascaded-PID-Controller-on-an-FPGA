// tb_pid_regs.v -- register bank: reset values, read/write, sign
// extension, shadow/commit on stb_outer, sticky W1C status, ID.
`timescale 1ns/1ps
`default_nettype none

module tb_pid_regs;
    reg clk = 1'b0;
    reg rst = 1'b1;
    always #10 clk = ~clk;
    integer errors = 0;

    reg  [5:0]  addr = 0;
    reg         wr = 0, rd = 0;
    reg  [31:0] wdata = 0;
    wire [31:0] rdata;
    reg         stb_outer = 0;
    reg         s_osat = 0, s_isat = 0, s_oovf = 0, s_iovf = 0, s_enc = 0;
    wire        enable, aw_o, aw_i, clr_int;
    wire signed [23:0] theta_ref, omega_max, v_max;
    wire signed [23:0] o_pr, o_py, o_bi, o_ad, o_bd, o_kt, i_pr, i_py, i_bi, i_ad, i_bd, i_kt;

    pid_regs dut (
        .clk(clk), .rst(rst), .avs_address(addr), .avs_write(wr), .avs_writedata(wdata),
        .avs_read(rd), .avs_readdata(rdata), .stb_outer(stb_outer),
        .st_outer_sat(s_osat), .st_inner_sat(s_isat), .st_outer_ovf(s_oovf),
        .st_inner_ovf(s_iovf), .st_enc_err(s_enc),
        .rb_theta_meas(24'sd100), .rb_omega_ref(-24'sd5), .rb_omega_meas(24'sd7),
        .rb_u(-24'sd9), .rb_count(-32'sd12345),
        .enable(enable), .aw_outer(aw_o), .aw_inner(aw_i), .clr_int(clr_int),
        .theta_ref(theta_ref), .omega_max(omega_max), .v_max(v_max),
        .o_pr(o_pr), .o_py(o_py), .o_bi(o_bi), .o_ad(o_ad), .o_bd(o_bd), .o_kt(o_kt),
        .i_pr(i_pr), .i_py(i_py), .i_bi(i_bi), .i_ad(i_ad), .i_bd(i_bd), .i_kt(i_kt));

    `include "pid_defaults.vh"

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

    task expect32;
        input [31:0] got, exp;
        input [8*32-1:0] msg;
        begin
            if (got !== exp) begin
                errors = errors + 1;
                $display("FAIL %0s: got %h expected %h", msg, got, exp);
            end
        end
    endtask

    reg [31:0] d;
    initial begin
        repeat (3) @(posedge clk);
        rst = 1'b0;
        // reset values
        expect32({8'd0, i_pr}, {8'd0, DEF_IN_C_PR}, "reset inner c_pr");
        expect32({8'd0, o_pr}, {8'd0, DEF_OUT_C_PR}, "reset outer c_pr");
        expect32({8'd0, v_max}, {8'd0, DEF_V_MAX}, "reset v_max");
        expect32({31'd0, enable}, 32'd0, "reset enable");
        rreg(6'h3F, d); expect32(d, 32'h50494443, "ID");
        // theta_ref acts at once, reads back sign-extended
        wreg(6'h02, 32'h00FF_0000);              // -1.0 rev in Q8.16 (24-bit)
        expect32({8'd0, theta_ref}, 32'h00FF0000, "theta_ref direct");
        rreg(6'h02, d); expect32(d, 32'hFFFF0000, "theta_ref sign-extended");
        // shadowed coefficient: no effect until commit + stb_outer
        wreg(6'h20, 32'h0000_1234);
        rreg(6'h20, d); expect32(d, 32'h00001234, "shadow readback");
        expect32({8'd0, i_pr}, {8'd0, DEF_IN_C_PR}, "active unchanged before commit");
        wreg(6'h00, 32'h0000_0003);               // enable + commit
        rreg(6'h00, d); expect32(d & 32'h3, 32'h3, "commit pending reads 1");
        expect32({8'd0, i_pr}, {8'd0, DEF_IN_C_PR}, "active unchanged before stb_outer");
        @(negedge clk) stb_outer = 1'b1;
        @(negedge clk) stb_outer = 1'b0;
        expect32({8'd0, i_pr}, 32'h00001234, "active after stb_outer");
        rreg(6'h00, d); expect32(d & 32'h3, 32'h1, "commit cleared");
        // the other coefficients and limits moved too (unchanged values)
        expect32({8'd0, o_pr}, {8'd0, DEF_OUT_C_PR}, "outer kept");
        // aw bits and the clear pulse
        wreg(6'h00, 32'h0000_001D);              // enable, aw o/i, clear
        expect32({29'd0, aw_i, aw_o, enable}, 32'h7, "ctrl bits");
        if (!clr_int) begin errors = errors + 1; $display("FAIL: clr_int not raised"); end
        @(negedge clk);
        if (clr_int)  begin errors = errors + 1; $display("FAIL: clr_int not a pulse"); end
        // sticky status, write-one-to-clear
        @(negedge clk) s_isat = 1'b1; s_enc = 1'b1;
        @(negedge clk) s_isat = 1'b0; s_enc = 1'b0;
        rreg(6'h01, d); expect32(d, 32'h12, "status sticky");
        wreg(6'h01, 32'h02);
        rreg(6'h01, d); expect32(d, 32'h10, "status W1C");
        // readback taps
        rreg(6'h31, d); expect32(d, 32'hFFFFFFFB, "omega_ref readback");
        rreg(6'h34, d); expect32(d, -32'sd12345, "count readback");
        if (errors == 0) $display("TEST PASSED tb_pid_regs");
        else             $display("TEST FAILED tb_pid_regs (%0d errors)", errors);
        $finish;
    end
endmodule

`default_nettype wire

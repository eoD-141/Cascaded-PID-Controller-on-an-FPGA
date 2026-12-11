// tb_quad_decoder.v -- direction, illegal transitions, clear and wrap.
`timescale 1ns/1ps
`default_nettype none

module tb_quad_decoder;
    reg clk = 1'b0;
    reg rst = 1'b1;
    reg clr = 1'b0;
    reg a = 1'b0, b = 1'b0;
    always #10 clk = ~clk;
    integer errors = 0;

    wire signed [31:0] cnt;
    wire               err;
    quad_decoder #(.CNT_W(32)) dut (.clk(clk), .rst(rst), .clr(clr), .a(a), .b(b),
                                    .count(cnt), .err(err));
    wire signed [7:0] cnt8;
    wire              err8;
    quad_decoder #(.CNT_W(8)) dut8 (.clk(clk), .rst(rst), .clr(clr), .a(a), .b(b),
                                    .count(cnt8), .err(err8));

    // Gray sequence, forward = A leads B: 00 -> 10 -> 11 -> 01 -> 00
    reg [1:0] phase = 2'd0;
    function [1:0] ab_of;
        input [1:0] p;
        case (p)
            2'd0: ab_of = 2'b00;
            2'd1: ab_of = 2'b10;
            2'd2: ab_of = 2'b11;
            default: ab_of = 2'b01;
        endcase
    endfunction

    task step;            // one count, then wait 4 clocks (edge spacing)
        input fwd;
        begin
            phase = fwd ? phase + 2'd1 : phase - 2'd1;
            {a, b} = ab_of(phase);
            repeat (4) @(posedge clk);
        end
    endtask

    task expect_cnt;
        input signed [31:0] e;
        input [8*24-1:0] msg;
        begin
            repeat (4) @(posedge clk);
            if (cnt !== e) begin
                errors = errors + 1;
                $display("FAIL %0s: count=%0d expected %0d", msg, cnt, e);
            end
        end
    endtask

    integer i;
    initial begin
        repeat (3) @(posedge clk);
        rst = 1'b0;
        for (i = 0; i < 1000; i = i + 1) step(1'b1);
        expect_cnt(1000, "forward");
        if (cnt8 !== -8'sd24) begin   // 1000 mod 256 = 232 = -24
            errors = errors + 1; $display("FAIL wrap: cnt8=%0d", cnt8);
        end
        for (i = 0; i < 1500; i = i + 1) step(1'b0);
        expect_cnt(-500, "reverse");
        if (err) begin errors = errors + 1; $display("FAIL: err set on legal moves"); end
        // illegal jump: both bits change at once
        phase = phase + 2'd2;
        {a, b} = ab_of(phase);
        expect_cnt(-500, "illegal holds count");
        if (!err) begin errors = errors + 1; $display("FAIL: err not set"); end
        @(posedge clk) clr = 1'b1;
        @(posedge clk) clr = 1'b0;
        expect_cnt(0, "clear");
        if (err) begin errors = errors + 1; $display("FAIL: err not cleared"); end
        for (i = 0; i < 37; i = i + 1) step(1'b1);
        expect_cnt(37, "after clear");
        if (errors == 0) $display("TEST PASSED tb_quad_decoder");
        else             $display("TEST FAILED tb_quad_decoder (%0d errors)", errors);
        $finish;
    end
endmodule

`default_nettype wire

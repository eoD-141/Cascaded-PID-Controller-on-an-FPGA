// tb_vel_est.v -- bit-exact check against sim/hex/velvec.hex
// (pairs of 32-bit words: count, expected omega in Q8.16).
`timescale 1ns/1ps
`default_nettype none

module tb_vel_est;
    localparam integer N = 3000;
    reg clk = 1'b0;
    reg rst = 1'b1;
    always #10 clk = ~clk;

    reg  [31:0] mem [0:2*N-1];
    reg         stb = 1'b0;
    reg  signed [31:0] count = 0;
    wire signed [23:0] omega;
    wire        valid;
    vel_est dut (.clk(clk), .rst(rst), .stb(stb), .count(count), .omega(omega), .valid(valid));

    localparam integer LAT = 3;
    integer i, errors = 0;
    reg signed [31:0] expw;
    initial begin
        $readmemh("sim/hex/velvec.hex", mem);
        repeat (3) @(posedge clk);
        rst = 1'b0;
        for (i = 0; i < N; i = i + 1) begin
            @(negedge clk);
            count = mem[2 * i];
            stb = 1'b1;
            @(negedge clk);
            stb = 1'b0;
            repeat (LAT - 1) @(negedge clk);   // valid comes LAT clocks after stb
            expw = mem[2 * i + 1];
            if (!valid || omega !== expw[23:0]) begin
                errors = errors + 1;
                if (errors < 10) $display("FAIL step %0d: omega=%0d expected %0d", i, omega, expw);
            end
        end
        if (errors == 0) $display("TEST PASSED tb_vel_est (%0d samples)", N);
        else             $display("TEST FAILED tb_vel_est (%0d errors)", errors);
        $finish;
    end
endmodule

`default_nettype wire

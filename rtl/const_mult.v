// const_mult.v
// Signed x times a non-negative constant K, built from shifts and adds so
// that it never uses a DSP block. Only the bits set in K produce adders
// (constant propagation removes the rest).
`timescale 1ns / 1ps
`default_nettype none

module const_mult #(
    parameter integer IN_W  = 24,
    parameter integer K     = 80000,   // 0 <= K < 2^K_W
    parameter integer K_W   = 17,
    parameter integer OUT_W = IN_W + K_W
) (
    input  wire signed [IN_W-1:0]  x,
    output reg  signed [OUT_W-1:0] y
);
    integer i;
    reg signed [OUT_W-1:0] xe;
    always @* begin
        xe = {{(OUT_W-IN_W){x[IN_W-1]}}, x};
        y  = {OUT_W{1'b0}};
        for (i = 0; i < K_W; i = i + 1)
            if (((K >> i) & 1) != 0)
                y = y + (xe <<< i);
    end
endmodule

`default_nettype wire

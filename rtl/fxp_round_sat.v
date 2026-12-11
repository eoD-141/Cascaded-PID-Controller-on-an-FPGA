// fxp_round_sat.v
// Convergent (round-half-to-even) removal of FRAC fraction bits followed
// by symmetric saturation to OUT_W bits.
//
//   y = sat( (x + 2^(FRAC-1) - 1 + x[FRAC]) >>> FRAC )
//
// Symmetric saturation clamps to [-(2^(OUT_W-1)-1), 2^(OUT_W-1)-1], so the
// most negative code is never produced and negation can never wrap.
// Purely combinational. FRAC = 0 gives saturation only.
// Bit-exact twin: sim/fxp.py (round_conv, sat).
// Limits: FRAC <= 31, OUT_W <= 32, and IN_W + 1 - FRAC >= OUT_W.
`timescale 1ns / 1ps
`default_nettype none

module fxp_round_sat #(
    parameter integer IN_W  = 52,
    parameter integer FRAC  = 18,
    parameter integer OUT_W = 24
) (
    input  wire signed [IN_W-1:0]  x,
    output wire signed [OUT_W-1:0] y,
    output wire                    sat     // 1 when saturation was applied
);
    localparam integer SH_W = IN_W + 1 - FRAC;   // width after the shift

    wire signed [IN_W:0] xe = {x[IN_W-1], x};
    wire signed [SH_W-1:0] shifted;

    generate
        if (FRAC > 0) begin : g_round
            wire signed [IN_W:0] bias = (1 <<< (FRAC - 1)) - 1;
            wire signed [IN_W:0] lsb  = {{IN_W{1'b0}}, x[FRAC]};
            /* verilator lint_off UNUSEDSIGNAL */  // low FRAC bits are dropped
            wire signed [IN_W:0] sum  = xe + bias + lsb;
            /* verilator lint_on UNUSEDSIGNAL */
            assign shifted = sum[IN_W:FRAC];
        end else begin : g_noround
            assign shifted = xe;
        end
    endgenerate

    localparam signed [SH_W-1:0] MAXV = (1 <<< (OUT_W - 1)) - 1;
    localparam signed [SH_W-1:0] MINV = -((1 <<< (OUT_W - 1)) - 1);

    wire hi = (shifted > MAXV);
    wire lo = (shifted < MINV);

    assign y   = hi ? MAXV[OUT_W-1:0] : (lo ? MINV[OUT_W-1:0] : shifted[OUT_W-1:0]);
    assign sat = hi | lo;
endmodule

`default_nettype wire

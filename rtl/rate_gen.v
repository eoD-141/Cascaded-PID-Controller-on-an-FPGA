// rate_gen.v
// One free-running up/down PWM carrier and every loop strobe derived from
// it, so the loops and the PWM can never drift apart. All outputs are
// single-cycle clock enables; there are no derived or gated clocks.
//
// Carrier: counts 0..HALF-1 up, then HALF-1..0 down (2*HALF clocks per
// period, each value twice). With 50 MHz and HALF = 1250 the carrier is
// 20 kHz.
//   stb_peak    last clock of the up ramp   (pulse centres)
//   stb_valley  last clock of the down ramp (duty reload point)
//   stb_outer   on every INNER_DIV*OUTER_DIV-th peak         (1 kHz)
//   stb_inner   PHASE clocks after every INNER_DIV-th peak   (10 kHz)
// stb_outer coincides with the peak that also starts an inner sample, so
// the inner loop always sees the omega_ref computed in the same period.
`timescale 1ns / 1ps
`default_nettype none

module rate_gen #(
    parameter integer HALF      = 1250,
    parameter integer INNER_DIV = 2,     // carrier periods per inner sample
    parameter integer OUTER_DIV = 10,    // inner samples per outer sample
    parameter integer PHASE     = 16     // stb_outer -> stb_inner delay
) (
    input  wire        clk,
    input  wire        rst,
    input  wire        en,
    output reg  [15:0] carrier,
    output reg         carrier_up,
    output wire        stb_peak,
    output wire        stb_valley,
    output reg         stb_outer,
    output reg         stb_inner
);
    localparam integer HALF_M1_I  = HALF - 1;
    localparam integer IDIV_M1_I  = INNER_DIV - 1;
    localparam integer ODIV_M1_I  = OUTER_DIV - 1;
    localparam [15:0]  HALF_M1    = HALF_M1_I[15:0];
    localparam [7:0]   IDIV_M1    = IDIV_M1_I[7:0];
    localparam [7:0]   ODIV_M1    = ODIV_M1_I[7:0];
    localparam [15:0]  PHASE_U    = PHASE[15:0];

    assign stb_peak   = en &  carrier_up & (carrier == HALF_M1);
    assign stb_valley = en & ~carrier_up & (carrier == 0);

    always @(posedge clk) begin
        if (rst) begin
            carrier    <= 16'd0;
            carrier_up <= 1'b1;
        end else if (en) begin
            if (carrier_up) begin
                if (carrier == HALF_M1)  carrier_up <= 1'b0;
                else                     carrier    <= carrier + 16'd1;
            end else begin
                if (carrier == 0)        carrier_up <= 1'b1;
                else                     carrier    <= carrier - 16'd1;
            end
        end
    end

    // which peaks start an inner sample, and which inner samples are outer
    reg [7:0]  peak_idx;
    reg [7:0]  inner_idx;
    reg [15:0] phase_cnt;
    reg        phase_run;
    wire       inner_peak = stb_peak & (peak_idx == 0);

    always @(posedge clk) begin
        if (rst) begin
            peak_idx  <= 8'd0;
            inner_idx <= 8'd0;
            phase_cnt <= 16'd0;
            phase_run <= 1'b0;
            stb_outer <= 1'b0;
            stb_inner <= 1'b0;
        end else begin
            stb_outer <= 1'b0;
            stb_inner <= 1'b0;
            if (stb_peak)
                peak_idx <= (peak_idx == IDIV_M1) ? 8'd0 : peak_idx + 8'd1;
            if (inner_peak) begin
                inner_idx <= (inner_idx == ODIV_M1) ? 8'd0 : inner_idx + 8'd1;
                stb_outer <= (inner_idx == 0);
                phase_run <= 1'b1;
                phase_cnt <= 16'd1;
            end else if (phase_run) begin
                if (phase_cnt == PHASE_U) begin
                    stb_inner <= 1'b1;
                    phase_run <= 1'b0;
                end
                phase_cnt <= phase_cnt + 16'd1;
            end
        end
    end
endmodule

`default_nettype wire

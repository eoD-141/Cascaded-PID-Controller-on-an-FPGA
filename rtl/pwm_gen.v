// pwm_gen.v
// Center-aligned PWM for a sign-magnitude H-bridge.
//
//   duty   = clamp( round_conv(u * K_PWM, Q_FRAC + K_FRAC), +-HALF )
//            K_PWM = HALF / V_BUS in Q.K_FRAC (counts per volt)
//   on     = carrier >= HALF - |duty|   -> exactly 2*|duty| clocks per
//            period, centred on the carrier peak
//   dir    = 1 when duty < 0 (reverse)
//
// u is captured into duty_pend on u_valid. It only becomes active on
// stb_valley, where the output is always off, so a pulse is never cut
// short. pwm_hi / pwm_lo drive the switching half-bridge as a
// complementary pair, with DEADTIME clocks where both are off after every
// edge.
// Bit-exact twin of the duty maths: sim/golden_fixed.py duty_from_u.
`timescale 1ns / 1ps
`default_nettype none

module pwm_gen #(
    parameter integer Q_INT    = 8,
    parameter integer Q_FRAC   = 16,
    parameter integer HALF     = 1250,
    parameter integer K_PWM    = 26667,
    parameter integer K_W      = 16,
    parameter integer K_FRAC   = 8,
    parameter integer DEADTIME = 10
) (
    input  wire                           clk,
    input  wire                           rst,
    input  wire                           en,
    input  wire [15:0]                    carrier,
    input  wire                           stb_valley,
    input  wire signed [Q_INT+Q_FRAC-1:0] u,
    input  wire                           u_valid,
    output reg  signed [16:0]             duty_act,   // signed counts
    output wire                           pwm_hi,
    output wire                           pwm_lo,
    output wire                           dir
);
    localparam integer W      = Q_INT + Q_FRAC;
    localparam integer PROD_W = W + K_W;
    localparam signed [16:0] HALF_S = HALF[16:0];
    localparam [7:0]         DT_U   = DEADTIME[7:0];

    wire signed [PROD_W-1:0] prod;
    const_mult #(.IN_W(W), .K(K_PWM), .K_W(K_W), .OUT_W(PROD_W))
        u_kpwm (.x(u), .y(prod));

    wire signed [16:0] d_round;
    fxp_round_sat #(.IN_W(PROD_W), .FRAC(Q_FRAC + K_FRAC), .OUT_W(17))
        u_round (.x(prod), .y(d_round), .sat());

    wire signed [16:0] d_clamp = (d_round >  HALF_S) ?  HALF_S :
                                 (d_round < -HALF_S) ? -HALF_S : d_round;

    reg signed [16:0] duty_pend;
    always @(posedge clk) begin
        if (rst) begin
            duty_pend <= 17'sd0;
            duty_act  <= 17'sd0;
        end else begin
            if (u_valid)    duty_pend <= d_clamp;
            if (stb_valley) duty_act  <= duty_pend;
        end
    end

    wire [16:0] mag     = duty_act[16] ? -duty_act : duty_act;
    wire [17:0] cmp_sum = {2'b00, carrier} + {1'b0, mag};
    wire        pwm_raw = en & (cmp_sum >= {1'b0, HALF_S});

    reg       pwm_q;
    reg [7:0] dt_cnt;
    always @(posedge clk) begin
        if (rst) begin
            pwm_q  <= 1'b0;
            dt_cnt <= 8'd0;
        end else begin
            pwm_q <= pwm_raw;
            if (pwm_raw != pwm_q)  dt_cnt <= DT_U;
            else if (dt_cnt != 0)  dt_cnt <= dt_cnt - 8'd1;
        end
    end

    assign pwm_hi = en &  pwm_q & (dt_cnt == 0);
    assign pwm_lo = en & ~pwm_q & (dt_cnt == 0);
    assign dir    = duty_act[16];
endmodule

`default_nettype wire

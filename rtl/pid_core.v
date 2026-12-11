// pid_core.v
// Reusable fixed-point PID with setpoint weighting, a first-order filtered
// derivative on the measurement (backward difference), Backward-Euler or
// Tustin integral, and back-calculation or clamping anti-windup.
//
// One 2-stage pipelined W x CW signed multiplier is time-shared by all six
// products of an update (one Cyclone V 27x27 DSP block for 24 x 24).
//
//   P   = c_pr*r - c_py*y
//   D   = c_ad*D[k-1] - c_bd*(y - y[k-1])
//   I-  = I[k-1] + c_bi*eps          eps = e (BE) or e + e[k-1] (Tustin)
//   v   = P + I- + D ;  u = clamp(sat(round(v)), +-u_max)
//   I   = clamp(I- + c_kt*sat(u - v), +-u_max)        aw_mode = 0
//   I   = (sat && e, v same sign) ? I[k-1] : I-        aw_mode = 1
//
// Formats: r, y, u, D in Q(Q_INT).(Q_FRAC); coefficients Q(C_INT).(C_FRAC);
// products Q.(Q_FRAC+C_FRAC) in W+CW bits; accumulators W+CW+GUARD bits;
// the integrator keeps the full Q_FRAC+C_FRAC fraction bits.
//
// Schedule (st = clocks after the start cycle):
//   st1 e, dy, eps; issue c_pr*r    st2 issue c_py*y    st3 issue c_ad*D
//   st4 issue c_bd*dy               st5 issue c_bi*eps  st7 I-, D update
//   st8 v                           st9 round v         st10 u, issue c_kt*(u-v)
//   st11 u_valid pulse              st12 integrator write-back, done
// u_valid is high 11 clocks after start; a new start is accepted
// from 13 clocks after the previous one.
//
// Bit-exact twin: sim/golden_fixed.py PidFixed.
`timescale 1ns / 1ps
`default_nettype none

module pid_core #(
    parameter integer Q_INT    = 8,
    parameter integer Q_FRAC   = 16,
    parameter integer C_INT    = 6,
    parameter integer C_FRAC   = 18,
    parameter integer GUARD    = 4,
    parameter integer I_TUSTIN = 0
) (
    input  wire                              clk,
    input  wire                              rst,
    input  wire                              clr_state,
    input  wire                              start,
    input  wire signed [Q_INT+Q_FRAC-1:0]    r,
    input  wire signed [Q_INT+Q_FRAC-1:0]    y,
    input  wire signed [C_INT+C_FRAC-1:0]    c_pr,
    input  wire signed [C_INT+C_FRAC-1:0]    c_py,
    input  wire signed [C_INT+C_FRAC-1:0]    c_bi,
    input  wire signed [C_INT+C_FRAC-1:0]    c_ad,
    input  wire signed [C_INT+C_FRAC-1:0]    c_bd,
    input  wire signed [C_INT+C_FRAC-1:0]    c_kt,
    input  wire signed [Q_INT+Q_FRAC-1:0]    u_max,     // positive
    input  wire                              aw_mode,   // 0 back-calc, 1 clamp
    output reg  signed [Q_INT+Q_FRAC-1:0]    u,
    output reg                               u_valid,
    output wire                              busy,
    output reg                               sat,
    output reg                               ovf        // sticky
);
    localparam integer W      = Q_INT + Q_FRAC;
    localparam integer CW     = C_INT + C_FRAC;
    localparam integer PROD_W = W + CW;
    localparam integer ACC_W  = PROD_W + GUARD;
    localparam integer I_W    = W + C_FRAC;
    localparam integer V16_W  = ACC_W - C_FRAC;

    // ------------------------------------------------------------------
    // latched operands for this update
    // ------------------------------------------------------------------
    reg signed [W-1:0]  r_q, y_q, umax_q;
    reg signed [CW-1:0] k_pr, k_py, k_bi, k_ad, k_bd, k_kt;
    reg                 aw_q;
    reg [3:0]           st;
    reg                 run;
    assign busy = run;

    // ------------------------------------------------------------------
    // state kept between updates
    // ------------------------------------------------------------------
    reg signed [I_W-1:0] I_st;      // integrator, Q.(Q_FRAC+C_FRAC)
    reg signed [W-1:0]   D_st;      // derivative, Q.Q_FRAC
    reg signed [W-1:0]   y_prev, e_prev;

    // ------------------------------------------------------------------
    // shared multiplier: operands registered, product registered
    // ------------------------------------------------------------------
    reg  signed [W-1:0]      mul_a;
    reg  signed [CW-1:0]     mul_b;
    reg  signed [PROD_W-1:0] prod;
    always @(posedge clk) prod <= mul_a * mul_b;

    wire signed [ACC_W-1:0] prod_x = {{GUARD{prod[PROD_W-1]}}, prod};

    // ------------------------------------------------------------------
    // error terms (st1), each saturated back to W bits
    // ------------------------------------------------------------------
    wire signed [W:0] e_full  = {r_q[W-1], r_q} - {y_q[W-1], y_q};
    wire signed [W:0] dy_full = {y_q[W-1], y_q} - {y_prev[W-1], y_prev};
    wire signed [W-1:0] e_s, dy_s, eps_t;
    fxp_round_sat #(.IN_W(W+1), .FRAC(0), .OUT_W(W)) u_e  (.x(e_full),  .y(e_s),  .sat());
    fxp_round_sat #(.IN_W(W+1), .FRAC(0), .OUT_W(W)) u_dy (.x(dy_full), .y(dy_s), .sat());
    wire signed [W:0] eps_full = {e_s[W-1], e_s} + {e_prev[W-1], e_prev};
    fxp_round_sat #(.IN_W(W+1), .FRAC(0), .OUT_W(W)) u_eps (.x(eps_full), .y(eps_t), .sat());
    wire signed [W-1:0] eps_s = (I_TUSTIN != 0) ? eps_t : e_s;

    reg signed [W-1:0] e_q, dy_q, eps_q;

    // ------------------------------------------------------------------
    // accumulators
    // ------------------------------------------------------------------
    reg signed [ACC_W-1:0] acc_v, acc_d, i_minus, v_q;
    reg signed [V16_W-1:0] v16_q;

    // v = acc_v + I- + acc_d, checked for overflow of ACC_W bits
    wire signed [ACC_W+1:0] v_sum = {{2{acc_v[ACC_W-1]}}, acc_v}
                                  + {{2{i_minus[ACC_W-1]}}, i_minus}
                                  + {{2{acc_d[ACC_W-1]}}, acc_d};
    wire signed [ACC_W-1:0] v_sat;
    wire                    v_ovf;
    fxp_round_sat #(.IN_W(ACC_W+2), .FRAC(0), .OUT_W(ACC_W)) u_vsat
        (.x(v_sum), .y(v_sat), .sat(v_ovf));

    // D state: round acc_d to Q.Q_FRAC and saturate
    wire signed [W-1:0] d_round;
    fxp_round_sat #(.IN_W(ACC_W), .FRAC(C_FRAC), .OUT_W(W)) u_dround
        (.x(acc_d), .y(d_round), .sat());

    // v rounded to Q.Q_FRAC, kept wide (V16_W bits)
    wire signed [V16_W-1:0] v16;
    fxp_round_sat #(.IN_W(ACC_W), .FRAC(C_FRAC), .OUT_W(V16_W)) u_vround
        (.x(v_q), .y(v16), .sat());

    // output: saturate to W, clamp to +-u_max
    wire signed [W-1:0] vs;
    fxp_round_sat #(.IN_W(V16_W), .FRAC(0), .OUT_W(W)) u_vs
        (.x(v16_q), .y(vs), .sat());
    wire signed [W-1:0] u_c = (vs >  umax_q) ?  umax_q :
                              (vs < -umax_q) ? -umax_q : vs;
    wire signed [V16_W-1:0] u_cx = {{(V16_W-W){u_c[W-1]}}, u_c};
    wire                    sat_c = (u_cx != v16_q);

    // back-calculation input: sat(u - v16)
    wire signed [V16_W:0] diff_full = {u_cx[V16_W-1], u_cx} - {v16_q[V16_W-1], v16_q};
    wire signed [W-1:0]   diff;
    fxp_round_sat #(.IN_W(V16_W+1), .FRAC(0), .OUT_W(W)) u_diff
        (.x(diff_full), .y(diff), .sat());

    // integrator update and clamp to +-u_max (aligned to I's fraction)
    wire signed [ACC_W-1:0] i_lim   = {{(ACC_W-W){umax_q[W-1]}}, umax_q} <<< C_FRAC;
    wire signed [ACC_W-1:0] i_prev  = {{(ACC_W-I_W){I_st[I_W-1]}}, I_st};
    wire                    e_pos   = ~e_q[W-1] & (e_q != 0);
    wire                    e_neg   =  e_q[W-1];
    wire                    v_pos   = ~v16_q[V16_W-1] & (v16_q != 0);
    wire                    v_neg   =  v16_q[V16_W-1];
    wire                    hold    = sat & ((e_pos & v_pos) | (e_neg & v_neg));
    wire signed [ACC_W-1:0] i_bc    = i_minus + prod_x;
    wire signed [ACC_W-1:0] i_new   = (aw_q == 1'b0) ? i_bc : (hold ? i_prev : i_minus);
    /* verilator lint_off UNUSEDSIGNAL */   // top bits are sign copies after the clamp
    wire signed [ACC_W-1:0] i_clamp = (i_new >  i_lim) ?  i_lim :
                                      (i_new < -i_lim) ? -i_lim : i_new;
    /* verilator lint_on UNUSEDSIGNAL */

    // ------------------------------------------------------------------
    // sequencer
    // ------------------------------------------------------------------
    always @(posedge clk) begin
        if (rst) begin
            run     <= 1'b0;
            st      <= 4'd0;
            u       <= {W{1'b0}};
            u_valid <= 1'b0;
            sat     <= 1'b0;
            ovf     <= 1'b0;
            I_st    <= {I_W{1'b0}};
            D_st    <= {W{1'b0}};
            y_prev  <= {W{1'b0}};
            e_prev  <= {W{1'b0}};
            mul_a   <= {W{1'b0}};
            mul_b   <= {CW{1'b0}};
        end else begin
            u_valid <= 1'b0;
            if (clr_state && !run) begin
                I_st   <= {I_W{1'b0}};
                D_st   <= {W{1'b0}};
                y_prev <= {W{1'b0}};
                e_prev <= {W{1'b0}};
                ovf    <= 1'b0;
            end
            if (!run) begin
                if (start) begin
                    r_q    <= r;      y_q  <= y;     umax_q <= u_max;
                    k_pr   <= c_pr;   k_py <= c_py;  k_bi   <= c_bi;
                    k_ad   <= c_ad;   k_bd <= c_bd;  k_kt   <= c_kt;
                    aw_q   <= aw_mode;
                    run    <= 1'b1;
                    st     <= 4'd1;
                end
            end else begin
                st <= st + 4'd1;
                case (st)
                    4'd1: begin
                        e_q <= e_s;  dy_q <= dy_s;  eps_q <= eps_s;
                        mul_a <= r_q;  mul_b <= k_pr;
                    end
                    4'd2: begin mul_a <= y_q;   mul_b <= k_py; end
                    4'd3: begin mul_a <= D_st;  mul_b <= k_ad; acc_v <= prod_x; end
                    4'd4: begin mul_a <= dy_q;  mul_b <= k_bd; acc_v <= acc_v - prod_x; end
                    4'd5: begin mul_a <= eps_q; mul_b <= k_bi; acc_d <= prod_x; end
                    4'd6: acc_d <= acc_d - prod_x;
                    4'd7: begin
                        i_minus <= i_prev + prod_x;
                        D_st    <= d_round;
                    end
                    4'd8: begin
                        v_q <= v_sat;
                        if (v_ovf) ovf <= 1'b1;
                    end
                    4'd9:  v16_q <= v16;
                    4'd10: begin
                        u       <= u_c;
                        sat     <= sat_c;
                        u_valid <= 1'b1;
                        mul_a   <= diff;  mul_b <= k_kt;
                    end
                    4'd12: begin
                        I_st   <= i_clamp[I_W-1:0];
                        y_prev <= y_q;
                        e_prev <= e_q;
                        run    <= 1'b0;
                        st     <= 4'd0;
                    end
                    default: ;
                endcase
            end
        end
    end
endmodule

`default_nettype wire

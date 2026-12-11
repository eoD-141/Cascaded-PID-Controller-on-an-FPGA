// vel_est.v
// Velocity from encoder count differences, in Q(Q_INT).(Q_FRAC) rev/s.
//
//   dc     = count - count_prev           (saturated to DC_W bits)
//   w_raw  = sat(dc * K_CNT)               K_CNT = f_sample / cpr in Q.16
//   acc   += w_raw - (acc >>> SHIFT)       shift-only IIR, DC gain 1
//   omega  = sat(acc >>> SHIFT)
//
// K_CNT is a constant, so the multiply is shifts and adds (no DSP).
// Bit-exact twin: sim/golden_fixed.py VelEstFixed.
`timescale 1ns / 1ps
`default_nettype none

module vel_est #(
    parameter integer Q_INT  = 8,
    parameter integer Q_FRAC = 16,
    parameter integer CNT_W  = 32,
    parameter integer DC_W   = 16,
    parameter integer K_CNT  = 80000,
    parameter integer K_W    = 17,
    parameter integer SHIFT  = 2
) (
    input  wire                        clk,
    input  wire                        rst,
    input  wire                        stb,
    input  wire signed [CNT_W-1:0]     count,
    output reg  signed [Q_INT+Q_FRAC-1:0] omega,
    output reg                         valid
);
    localparam integer W     = Q_INT + Q_FRAC;
    localparam integer RAW_W = DC_W + K_W;
    localparam integer ACC_W = W + SHIFT + 1;

    reg  signed [CNT_W-1:0] cnt_prev;
    reg  signed [ACC_W-1:0] acc;

    // Three register stages, so no path holds more than one adder chain
    // (the single-cycle version missed 50 MHz on Cyclone V):
    //   stage 1: dc   = sat(count - cnt_prev)
    //   stage 2: w    = sat(dc * K_CNT)          shift-add chain
    //   stage 3: acc  += w - (acc >>> SHIFT);  omega = sat(acc >>> SHIFT)
    // valid rises 3 clocks after stb. Results are unchanged.
    reg  signed [DC_W-1:0]  dc_q;
    reg  signed [W-1:0]     w_q;
    reg                     v1, v2;

    // count difference (wrap-safe), saturated to DC_W bits
    wire signed [CNT_W-1:0] dc_full = count - cnt_prev;
    wire signed [DC_W-1:0]  dc;
    fxp_round_sat #(.IN_W(CNT_W), .FRAC(0), .OUT_W(DC_W))
        u_dc_sat (.x(dc_full), .y(dc), .sat());

    wire signed [RAW_W-1:0] raw_full;
    const_mult #(.IN_W(DC_W), .K(K_CNT), .K_W(K_W), .OUT_W(RAW_W))
        u_kcnt (.x(dc_q), .y(raw_full));

    wire signed [W-1:0] w_raw;
    fxp_round_sat #(.IN_W(RAW_W), .FRAC(0), .OUT_W(W))
        u_raw_sat (.x(raw_full), .y(w_raw), .sat());

    wire signed [ACC_W-1:0] w_raw_x = $signed({{(ACC_W-W){w_q[W-1]}}, w_q});
    wire signed [ACC_W-1:0] acc_next = acc + w_raw_x - (acc >>> SHIFT);

    wire signed [W-1:0] omega_next;
    fxp_round_sat #(.IN_W(ACC_W), .FRAC(0), .OUT_W(W))
        u_out_sat (.x(acc_next >>> SHIFT), .y(omega_next), .sat());

    always @(posedge clk) begin
        if (rst) begin
            cnt_prev <= {CNT_W{1'b0}};
            dc_q     <= {DC_W{1'b0}};
            w_q      <= {W{1'b0}};
            acc      <= {ACC_W{1'b0}};
            omega    <= {W{1'b0}};
            v1       <= 1'b0;
            v2       <= 1'b0;
            valid    <= 1'b0;
        end else begin
            v1    <= stb;
            v2    <= v1;
            valid <= v2;
            if (stb) begin
                cnt_prev <= count;
                dc_q     <= dc;
            end
            if (v1) w_q <= w_raw;
            if (v2) begin
                acc   <= acc_next;
                omega <= omega_next;
            end
        end
    end
endmodule

`default_nettype wire

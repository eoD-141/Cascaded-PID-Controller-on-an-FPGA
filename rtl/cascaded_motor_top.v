// cascaded_motor_top.v
// Cascaded position/velocity controller for a PM DC motor.
//
//   quad_decoder -> theta_meas (Q8.16 rev) ----------------+
//        |                                                 v
//        +-> vel_est -> omega_meas      theta_ref -> [outer pid_core, 1 kHz]
//                          |                               | omega_ref (clamped)
//                          v                               v
//                   [inner pid_core, 10 kHz] <-------------+
//                          | u (V, clamped)
//                          v
//                       pwm_gen (20 kHz center-aligned) -> H-bridge
//
// One clock; rate_gen supplies every enable strobe. pid_regs holds the
// gains, limits and setpoint behind a 32-bit Avalon-MM slave.
`timescale 1ns / 1ps
`default_nettype none

module cascaded_motor_top #(
    parameter integer Q_INT     = 8,
    parameter integer Q_FRAC    = 16,
    parameter integer C_INT     = 6,
    parameter integer C_FRAC    = 18,
    parameter integer GUARD     = 4,
    parameter integer HALF      = 1250,   // 50 MHz / (2 * 20 kHz)
    parameter integer INNER_DIV = 2,      // 10 kHz inner loop
    parameter integer OUTER_DIV = 10,     // 1 kHz outer loop
    parameter integer PHASE     = 16,
    parameter integer CPR_LOG2  = 13,     // 8192 counts/rev
    parameter integer K_CNT     = 80000,  // 10 kHz / 8192 in Q.16
    parameter integer VEL_SHIFT = 2,
    parameter integer K_PWM     = 26667,  // 1250 / 12 V in Q.8
    parameter integer DEADTIME  = 10,
    parameter integer I_TUSTIN  = 0
) (
    input  wire        clk,
    input  wire        rst,
    // encoder
    input  wire        enc_a,
    input  wire        enc_b,
    // Avalon-MM slave
    input  wire [5:0]  avs_address,
    input  wire        avs_write,
    input  wire [31:0] avs_writedata,
    input  wire        avs_read,
    output wire [31:0] avs_readdata,
    // H-bridge
    output wire        pwm_hi,
    output wire        pwm_lo,
    output wire        pwm_dir,
    // debug taps (unused in hardware; used by the testbench)
    output wire signed [Q_INT+Q_FRAC-1:0] dbg_theta_meas,
    output wire signed [Q_INT+Q_FRAC-1:0] dbg_omega_ref,
    output wire signed [Q_INT+Q_FRAC-1:0] dbg_omega_meas,
    output wire signed [Q_INT+Q_FRAC-1:0] dbg_u,
    output wire signed [16:0]             dbg_duty,
    output wire                           dbg_u_valid,
    output wire                           dbg_stb_peak,
    output wire                           dbg_stb_valley,
    output wire                           dbg_stb_outer,
    output wire                           dbg_enable
);
    localparam integer W  = Q_INT + Q_FRAC;
    localparam integer CW = C_INT + C_FRAC;

    // ---------------- timing ----------------
    wire [15:0] carrier;
    wire        carrier_up, stb_peak, stb_valley, stb_outer, stb_inner;
    rate_gen #(.HALF(HALF), .INNER_DIV(INNER_DIV), .OUTER_DIV(OUTER_DIV), .PHASE(PHASE))
        u_rate (.clk(clk), .rst(rst), .en(1'b1), .carrier(carrier), .carrier_up(carrier_up),
                .stb_peak(stb_peak), .stb_valley(stb_valley),
                .stb_outer(stb_outer), .stb_inner(stb_inner));

    // ---------------- registers ----------------
    wire               enable, aw_outer, aw_inner, clr_int;
    wire signed [W-1:0]  theta_ref, omega_max, v_max;
    wire signed [CW-1:0] o_pr, o_py, o_bi, o_ad, o_bd, o_kt;
    wire signed [CW-1:0] i_pr, i_py, i_bi, i_ad, i_bd, i_kt;
    wire               o_sat, i_sat, o_ovf, i_ovf, enc_err;
    wire signed [31:0] count;
    wire signed [W-1:0] theta_meas, omega_meas, omega_ref_w, u_inner;
    reg  signed [W-1:0] omega_ref;
    wire o_valid, i_valid, o_busy, i_busy;

    pid_regs #(.W(W), .CW(CW)) u_regs (
        .clk(clk), .rst(rst),
        .avs_address(avs_address), .avs_write(avs_write), .avs_writedata(avs_writedata),
        .avs_read(avs_read), .avs_readdata(avs_readdata),
        .stb_outer(stb_outer),
        .st_outer_sat(o_valid & o_sat), .st_inner_sat(i_valid & i_sat),
        .st_outer_ovf(o_ovf), .st_inner_ovf(i_ovf), .st_enc_err(enc_err),
        .rb_theta_meas(theta_meas), .rb_omega_ref(omega_ref), .rb_omega_meas(omega_meas),
        .rb_u(u_inner), .rb_count(count),
        .enable(enable), .aw_outer(aw_outer), .aw_inner(aw_inner), .clr_int(clr_int),
        .theta_ref(theta_ref), .omega_max(omega_max), .v_max(v_max),
        .o_pr(o_pr), .o_py(o_py), .o_bi(o_bi), .o_ad(o_ad), .o_bd(o_bd), .o_kt(o_kt),
        .i_pr(i_pr), .i_py(i_py), .i_bi(i_bi), .i_ad(i_ad), .i_bd(i_bd), .i_kt(i_kt));

    // ---------------- measurement ----------------
    quad_decoder #(.CNT_W(32)) u_quad (
        .clk(clk), .rst(rst), .clr(1'b0), .a(enc_a), .b(enc_b),
        .count(count), .err(enc_err));

    // theta = count / 2^CPR_LOG2 rev, i.e. count << (Q_FRAC - CPR_LOG2)
    localparam integer TH_W = 32 + Q_FRAC - CPR_LOG2;
    wire signed [TH_W-1:0] count_x    = {{(TH_W-32){count[31]}}, count};
    wire signed [TH_W-1:0] theta_wide = count_x <<< (Q_FRAC - CPR_LOG2);
    fxp_round_sat #(.IN_W(TH_W), .FRAC(0), .OUT_W(W))
        u_theta (.x(theta_wide), .y(theta_meas), .sat());

    wire vel_valid;
    vel_est #(.Q_INT(Q_INT), .Q_FRAC(Q_FRAC), .CNT_W(32), .K_CNT(K_CNT), .SHIFT(VEL_SHIFT))
        u_vel (.clk(clk), .rst(rst), .stb(stb_inner), .count(count),
               .omega(omega_meas), .valid(vel_valid));

    // ---------------- outer loop: position -> velocity command ----------------
    pid_core #(.Q_INT(Q_INT), .Q_FRAC(Q_FRAC), .C_INT(C_INT), .C_FRAC(C_FRAC),
               .GUARD(GUARD), .I_TUSTIN(I_TUSTIN)) u_outer_pid (
        .clk(clk), .rst(rst), .clr_state(clr_int), .start(stb_outer & enable),
        .r(theta_ref), .y(theta_meas),
        .c_pr(o_pr), .c_py(o_py), .c_bi(o_bi), .c_ad(o_ad), .c_bd(o_bd), .c_kt(o_kt),
        .u_max(omega_max), .aw_mode(aw_outer),
        .u(omega_ref_w), .u_valid(o_valid), .busy(o_busy), .sat(o_sat), .ovf(o_ovf));

    always @(posedge clk) begin
        if (rst || !enable) omega_ref <= {W{1'b0}};
        else if (o_valid)   omega_ref <= omega_ref_w;
    end

    // ---------------- inner loop: velocity -> voltage ----------------
    pid_core #(.Q_INT(Q_INT), .Q_FRAC(Q_FRAC), .C_INT(C_INT), .C_FRAC(C_FRAC),
               .GUARD(GUARD), .I_TUSTIN(I_TUSTIN)) u_inner_pid (
        .clk(clk), .rst(rst), .clr_state(clr_int), .start(vel_valid & enable),
        .r(omega_ref), .y(omega_meas),
        .c_pr(i_pr), .c_py(i_py), .c_bi(i_bi), .c_ad(i_ad), .c_bd(i_bd), .c_kt(i_kt),
        .u_max(v_max), .aw_mode(aw_inner),
        .u(u_inner), .u_valid(i_valid), .busy(i_busy), .sat(i_sat), .ovf(i_ovf));

    // ---------------- PWM ----------------
    wire signed [16:0] duty_act;
    pwm_gen #(.Q_INT(Q_INT), .Q_FRAC(Q_FRAC), .HALF(HALF), .K_PWM(K_PWM), .DEADTIME(DEADTIME))
        u_pwm (.clk(clk), .rst(rst | ~enable), .en(enable), .carrier(carrier),
               .stb_valley(stb_valley), .u(u_inner), .u_valid(i_valid),
               .duty_act(duty_act), .pwm_hi(pwm_hi), .pwm_lo(pwm_lo), .dir(pwm_dir));

    assign dbg_theta_meas = theta_meas;
    assign dbg_omega_ref  = omega_ref;
    assign dbg_omega_meas = omega_meas;
    assign dbg_u          = u_inner;
    assign dbg_duty       = duty_act;
    assign dbg_u_valid    = i_valid;
    assign dbg_stb_peak   = stb_peak;
    assign dbg_stb_valley = stb_valley;
    assign dbg_stb_outer  = stb_outer;
    assign dbg_enable     = enable;

    // unused by design
    wire unused = &{1'b0, carrier_up, o_busy, i_busy};
endmodule

`default_nettype wire

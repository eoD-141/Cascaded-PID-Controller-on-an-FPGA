// dc_motor_plant.v  (simulation only)
// Fixed-point discrete DC motor, states x = [i (A), omega (rev/s),
// theta (rev)] in Q16.40, advanced by one 25 us ZOH step per 'step' pulse:
//
//   x[n+1] = sat( round_conv( Ad*x + (Bv<<40)*duty + Bt*t_load , 40 ) )
//
// Ad (9 words) and Bv/Bt (6 words) are read with $readmemh from the files
// the golden model writes. Bv is per PWM duty count, Bt per N*m.
// Bit-exact twin: sim/golden_fixed.py PlantFixed.
`timescale 1ns/1ps
`default_nettype none

module dc_motor_plant #(
    parameter integer PW   = 56,
    parameter integer F    = 40,
    parameter integer CPR_LOG2 = 13
) (
    input  wire                 clk,
    input  wire                 rst,
    input  wire                 step,
    input  wire signed [16:0]   duty,
    input  wire signed [PW-1:0] t_load,     // Q16.40 N*m
    output reg  signed [PW-1:0] x_i,
    output reg  signed [PW-1:0] x_w,
    output reg  signed [PW-1:0] x_th,
    output wire signed [31:0]   count       // floor(theta * 2^CPR_LOG2)
);
    reg [PW-1:0] ad_mem [0:8];
    reg [PW-1:0] bd_mem [0:5];
    initial begin
        $readmemh("sim/hex/plant_Ad.hex", ad_mem);
        $readmemh("sim/hex/plant_Bd.hex", bd_mem);
    end

    function signed [127:0] sx;   // sign-extend a PW-bit memory word
        input [PW-1:0] v;
        sx = {{(128-PW){v[PW-1]}}, v};
    endfunction

    function signed [PW-1:0] rnd_sat;     // convergent round by F, saturate
        input signed [127:0] s;
        reg signed [127:0] q, m;
        begin
            q = (s + ((128'sd1 <<< (F - 1)) - 1) + ((s >>> F) & 128'sd1)) >>> F;
            m = (128'sd1 <<< (PW - 1)) - 1;
            if (q > m)       q = m;
            else if (q < -m) q = -m;
            rnd_sat = q[PW-1:0];
        end
    endfunction

    function signed [127:0] row;
        input integer r;
        input signed [PW-1:0] a0, a1, a2;
        input signed [16:0]   d;
        input signed [PW-1:0] tl;
        begin
            row = sx(ad_mem[3*r]) * a0 + sx(ad_mem[3*r+1]) * a1 + sx(ad_mem[3*r+2]) * a2
                + (sx(bd_mem[r]) <<< F) * d + sx(bd_mem[3+r]) * tl;
        end
    endfunction

    always @(posedge clk) begin
        if (rst) begin
            x_i <= 0; x_w <= 0; x_th <= 0;
        end else if (step) begin
            x_i  <= rnd_sat(row(0, x_i, x_w, x_th, duty, t_load));
            x_w  <= rnd_sat(row(1, x_i, x_w, x_th, duty, t_load));
            x_th <= rnd_sat(row(2, x_i, x_w, x_th, duty, t_load));
        end
    end

    wire signed [PW-1:0] th_cnt = x_th >>> (F - CPR_LOG2);
    assign count = th_cnt[31:0];
endmodule

`default_nettype wire

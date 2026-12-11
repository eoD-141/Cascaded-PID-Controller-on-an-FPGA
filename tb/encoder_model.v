// encoder_model.v  (simulation only)
// Turns a target count into quadrature A/B edges, one count every SPACING
// clocks, in the decoder's convention (A leads B = count up:
// AB = 00 -> 10 -> 11 -> 01 -> 00). SPACING >= 4 keeps the decoder's 2-FF
// synchronizer from ever missing a state.
`timescale 1ns/1ps
`default_nettype none

module encoder_model #(
    parameter integer SPACING = 4
) (
    input  wire               clk,
    input  wire               rst,
    input  wire signed [31:0] target,
    output reg                a,
    output reg                b,
    output reg  signed [31:0] position,   // count currently on A/B
    output wire               settled
);
    reg [7:0] gap;
    assign settled = (position == target);

    function [1:0] ab_of;
        input [1:0] p;
        case (p)
            2'd0: ab_of = 2'b00;
            2'd1: ab_of = 2'b10;
            2'd2: ab_of = 2'b11;
            default: ab_of = 2'b01;
        endcase
    endfunction

    always @(posedge clk) begin
        if (rst) begin
            position <= 0;
            gap      <= 0;
            {a, b}   <= 2'b00;
        end else if (gap != 0) begin
            gap <= gap - 8'd1;
        end else if (position != target) begin
            if (target > position) begin
                position <= position + 1;
                {a, b}   <= ab_of(position[1:0] + 2'd1);
            end else begin
                position <= position - 1;
                {a, b}   <= ab_of(position[1:0] - 2'd1);
            end
            gap <= SPACING - 1;
        end
    end
endmodule

`default_nettype wire

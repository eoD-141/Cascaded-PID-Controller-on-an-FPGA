// quad_decoder.v
// x4 quadrature decoder with a 2-FF synchronizer on each input.
// Forward (count up) when A leads B:  AB = 00 -> 10 -> 11 -> 01 -> 00.
// A transition that changes both bits at once is illegal: the count does
// not move and the sticky err flag is set (cleared by clr or rst).
// The count is a free-running two's-complement value that wraps; the
// consumers only use differences or saturate it.
`timescale 1ns / 1ps
`default_nettype none

module quad_decoder #(
    parameter integer CNT_W = 32
) (
    input  wire                    clk,
    input  wire                    rst,
    input  wire                    clr,
    input  wire                    a,       // asynchronous encoder inputs
    input  wire                    b,
    output reg  signed [CNT_W-1:0] count,
    output reg                     err
);
    reg [1:0] a_sync, b_sync;   // synchronizer stages
    reg [1:0] prev;             // last synchronized {A,B}

    wire [1:0] cur = {a_sync[1], b_sync[1]};

    always @(posedge clk) begin
        if (rst) begin
            a_sync <= 2'b00;
            b_sync <= 2'b00;
        end else begin
            a_sync <= {a_sync[0], a};
            b_sync <= {b_sync[0], b};
        end
    end

    always @(posedge clk) begin
        if (rst) begin
            prev  <= 2'b00;
            count <= {CNT_W{1'b0}};
            err   <= 1'b0;
        end else begin
            prev <= cur;
            if (clr) begin
                count <= {CNT_W{1'b0}};
                err   <= 1'b0;
            end else begin
                case ({prev, cur})
                    4'b00_10, 4'b10_11, 4'b11_01, 4'b01_00:
                        count <= count + 1'b1;
                    4'b00_01, 4'b01_11, 4'b11_10, 4'b10_00:
                        count <= count - 1'b1;
                    4'b00_11, 4'b11_00, 4'b01_10, 4'b10_01:
                        err <= 1'b1;
                    default: ;   // no change
                endcase
            end
        end
    end
endmodule

`default_nettype wire

// tb_rate_gen.v -- strobe periods, phase and carrier shape.
`timescale 1ns/1ps
`default_nettype none

module tb_rate_gen;
    reg clk = 1'b0;
    reg rst = 1'b1;
    always #10 clk = ~clk;
    integer errors = 0;

    // small instance for exhaustive timing checks
    localparam integer H = 10, ID = 2, OD = 3, PH = 4;
    wire [15:0] car;
    wire        up, pk, va, so, si;
    rate_gen #(.HALF(H), .INNER_DIV(ID), .OUTER_DIV(OD), .PHASE(PH))
        dut (.clk(clk), .rst(rst), .en(1'b1), .carrier(car), .carrier_up(up),
             .stb_peak(pk), .stb_valley(va), .stb_outer(so), .stb_inner(si));

    // default instance (50 MHz: 20 kHz carrier, 10 kHz inner, 1 kHz outer)
    wire [15:0] car2;
    wire        up2, pk2, va2, so2, si2;
    rate_gen dut2 (.clk(clk), .rst(rst), .en(1'b1), .carrier(car2), .carrier_up(up2),
                   .stb_peak(pk2), .stb_valley(va2), .stb_outer(so2), .stb_inner(si2));

    integer cyc = 0;
    integer last_pk = -1, last_va = -1, last_si = -1, last_so = -1;
    integer n_pk = 0, n_si = 0, n_so = 0;
    integer last_si2 = -1, last_so2 = -1, n_si2 = 0, n_so2 = 0;
    integer prev_car;

    task check;
        input cond;
        input [8*48-1:0] msg;
        begin
            if (!cond) begin
                errors = errors + 1;
                if (errors < 20) $display("FAIL @%0d: %0s", cyc, msg);
            end
        end
    endtask

    always @(posedge clk) if (!rst) begin
        cyc = cyc + 1;
        // carrier moves by exactly one, or holds once at each turn
        if (cyc > 2) check((car == prev_car + 1) || (car == prev_car - 1) || (car == prev_car),
                           "carrier step");
        check(car < H, "carrier range");
        prev_car = car;
        if (pk) begin
            check(car == H - 1, "peak value");
            if (last_pk >= 0) check(cyc - last_pk == 2 * H, "peak period");
            if (last_va >= 0) check(cyc - last_va == H, "valley->peak spacing");
            last_pk = cyc; n_pk = n_pk + 1;
        end
        if (va) begin
            check(car == 0, "valley value");
            if (last_va >= 0) check(cyc - last_va == 2 * H, "valley period");
            last_va = cyc;
        end
        if (si) begin
            if (last_si >= 0) check(cyc - last_si == 2 * H * ID, "inner period");
            last_si = cyc; n_si = n_si + 1;
        end
        if (so) begin
            if (last_so >= 0) check(cyc - last_so == 2 * H * ID * OD, "outer period");
            last_so = cyc; n_so = n_so + 1;
        end
        if (si && last_so >= 0 && (n_si - 1) % OD == 0)
            check(cyc - last_so == PH, "outer->inner phase");
        if (si2) begin
            if (last_si2 >= 0) check(cyc - last_si2 == 5000, "default inner period");
            last_si2 = cyc; n_si2 = n_si2 + 1;
        end
        if (so2) begin
            if (last_so2 >= 0) check(cyc - last_so2 == 50000, "default outer period");
            last_so2 = cyc; n_so2 = n_so2 + 1;
        end
    end

    initial begin
        prev_car = 0;
        repeat (3) @(posedge clk);
        rst = 1'b0;
        repeat (160000) @(posedge clk);
        check(n_so >= 10 && n_si >= 30 && n_pk >= 60, "enough small strobes");
        check(n_so2 >= 3 && n_si2 >= 30, "enough default strobes");
        if (errors == 0) $display("TEST PASSED tb_rate_gen (%0d outer, %0d inner strobes)", n_so, n_si);
        else             $display("TEST FAILED tb_rate_gen (%0d errors)", errors);
        $finish;
    end
endmodule

`default_nettype wire

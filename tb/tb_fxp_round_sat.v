// tb_fxp_round_sat.v -- exhaustive check of convergent rounding and
// symmetric saturation on a reduced width, plus random checks at the
// pid_core width (52 -> 24 bits, 18 fraction bits dropped).
`timescale 1ns/1ps
`default_nettype none

module tb_fxp_round_sat;
    integer errors = 0;
    integer i;

    // ---- small instance: 10-bit in, drop 3, saturate to 5 bits --------
    reg  signed [9:0] xs;
    wire signed [4:0] ys;
    wire              ss;
    fxp_round_sat #(.IN_W(10), .FRAC(3), .OUT_W(5)) dut_s (.x(xs), .y(ys), .sat(ss));

    // ---- saturation only: FRAC = 0 -------------------------------------
    wire signed [4:0] yz;
    wire              sz;
    fxp_round_sat #(.IN_W(10), .FRAC(0), .OUT_W(5)) dut_z (.x(xs), .y(yz), .sat(sz));

    // ---- pid_core width --------------------------------------------------
    reg  signed [51:0] xb;
    wire signed [23:0] yb;
    wire               sb;
    fxp_round_sat #(.IN_W(52), .FRAC(18), .OUT_W(24)) dut_b (.x(xb), .y(yb), .sat(sb));

    // reference model: round half to even, then symmetric saturation
    function signed [63:0] ref_round;
        input signed [63:0] x;
        input integer       f;
        input integer       w;
        reg signed [63:0] q, rem, half, m;
        begin
            q = x >>> f;
            rem = x - (q <<< f);
            half = (f > 0) ? (64'sd1 <<< (f - 1)) : 64'sd0;
            if (f > 0 && (rem > half || (rem == half && q[0])))
                q = q + 1;
            m = (64'sd1 <<< (w - 1)) - 1;
            if (q > m)       q = m;
            else if (q < -m) q = -m;
            ref_round = q;
        end
    endfunction

    function signed [63:0] ref_satflag;
        input signed [63:0] x;
        input integer       f;
        input integer       w;
        reg signed [63:0] q, rem, half, m;
        begin
            q = x >>> f;
            rem = x - (q <<< f);
            half = (f > 0) ? (64'sd1 <<< (f - 1)) : 64'sd0;
            if (f > 0 && (rem > half || (rem == half && q[0])))
                q = q + 1;
            m = (64'sd1 <<< (w - 1)) - 1;
            ref_satflag = (q > m || q < -m) ? 1 : 0;
        end
    endfunction

    reg signed [63:0] exp_y;
    reg [31:0] seed;
    initial begin
        seed = 32'd12345;
        for (i = -512; i < 512; i = i + 1) begin
            xs = i;
            #1;
            exp_y = ref_round(i, 3, 5);
            if (ys !== exp_y[4:0] || ss !== ref_satflag(i, 3, 5)) begin
                errors = errors + 1;
                if (errors < 10) $display("FAIL round x=%0d y=%0d exp=%0d", i, ys, exp_y);
            end
            exp_y = ref_round(i, 0, 5);
            if (yz !== exp_y[4:0] || sz !== ref_satflag(i, 0, 5)) begin
                errors = errors + 1;
                if (errors < 10) $display("FAIL sat x=%0d y=%0d exp=%0d", i, yz, exp_y);
            end
        end
        // the most negative input must never produce the most negative code
        xs = -512; #1;
        if (ys == -16) begin errors = errors + 1; $display("FAIL: -2^(W-1) produced"); end
        // random checks at full width, biased toward ties and the limits
        for (i = 0; i < 20000; i = i + 1) begin
            xb = {$random(seed), $random(seed)};
            if (i % 4 == 1) xb = {xb[51:18], 18'h20000};          // exact tie
            if (i % 4 == 2) xb = xb >>> (i % 30);                   // small values
            #1;
            exp_y = ref_round(xb, 18, 24);
            if (yb !== exp_y[23:0] || sb !== ref_satflag(xb, 18, 24)) begin
                errors = errors + 1;
                if (errors < 10) $display("FAIL wide x=%0d y=%0d exp=%0d", xb, yb, exp_y);
            end
        end
        if (errors == 0) $display("TEST PASSED tb_fxp_round_sat");
        else             $display("TEST FAILED tb_fxp_round_sat (%0d errors)", errors);
        $finish;
    end
endmodule

`default_nettype wire

`timescale 1ns/1ps
// ============================================================================
//  tb_ecg.v - self-checking testbench for ecg_denoise_top (inside fir_fpga.v)
//
//  Run (Icarus Verilog, from the folder that holds the .hex files):
//      iverilog -g2012 -o code.vvp fir_fpga.v tb_ecg.v
//      vvp code.vvp
//
//  Input : ecg_in.hex   MIT-BIH record 208 excerpt + baseline wander + Gaussian noise,
//                       followed by full-scale steps that force every stage to saturate.
//  Golden: exp_bw.hex, exp_lpf.hex, exp_out.hex   (bit-exact Python model, gen_ecg.py)
//  Check : stage 1, stage 2 and the final output are compared sample by sample.
//  Output: ecg_out.csv  (n, input, after stage 1, after stage 2, final) for plotting.
//  Samples are fed by sample_tick, one every PERIOD clocks (a real design uses 100 MHz / 360 Hz).
// ============================================================================
module tb_ecg;
    localparam NS     = 892;            // must match gen_ecg.py (700 ECG + 192 steps)
    localparam PERIOD = 48;             // clocks per sample; must exceed the stage latency

    reg clk, rst;
    initial clk = 0;
    always #5 clk = ~clk;

    reg [15:0] mem_in  [0:NS-1];
    reg [15:0] exp_bw  [0:NS-1];
    reg [15:0] exp_lpf [0:NS-1];
    reg [15:0] exp_out [0:NS-1];

    wire tick;
    sample_tick #(.CLK_HZ(PERIOD * 360), .FS(360)) u_tick (.clk(clk), .rst(rst), .tick(tick));

    reg  signed [15:0] ecg_in;
    wire               out_valid, bw_valid, lpf_valid;
    wire signed [15:0] ecg_out, bw_out, lpf_out;
    wire [7:0]         lpf_latency, sg_latency;

    ecg_denoise_top dut (
        .clk(clk), .rst(rst), .in_valid(tick), .ecg_in(ecg_in),
        .out_valid(out_valid), .ecg_out(ecg_out),
        .bw_valid(bw_valid), .bw_out(bw_out),
        .lpf_valid(lpf_valid), .lpf_out(lpf_out),
        .lpf_latency(lpf_latency), .sg_latency(sg_latency)
    );

    // ---- feed one sample per tick; the DUT samples the old value on the same edge ----
    integer idx;
    always @(posedge clk) begin
        if (!rst && tick) begin
            idx <= idx + 1;
            if (idx + 1 < NS) ecg_in <= mem_in[idx + 1];
        end
    end

    // ---- compare ----
    integer n_bw, n_lpf, n_out;
    integer e_bw, e_lpf, e_out;
    integer fcsv;
    reg signed [15:0] act_bw  [0:NS-1];       // hardware outputs, kept for the table and CSV
    reg signed [15:0] act_lpf [0:NS-1];

    always @(posedge clk) if (!rst && bw_valid && n_bw < NS) begin
        act_bw[n_bw] = bw_out;
        if (bw_out !== exp_bw[n_bw]) begin
            e_bw = e_bw + 1;
            if (e_bw < 4) $display("stage 1 MISMATCH n=%0d got=%0d exp=%0d", n_bw, bw_out, $signed(exp_bw[n_bw]));
        end
        n_bw = n_bw + 1;
    end

    always @(posedge clk) if (!rst && lpf_valid && n_lpf < NS) begin
        act_lpf[n_lpf] = lpf_out;
        if (lpf_out !== exp_lpf[n_lpf]) begin
            e_lpf = e_lpf + 1;
            if (e_lpf < 4) $display("stage 2 MISMATCH n=%0d got=%0d exp=%0d", n_lpf, lpf_out, $signed(exp_lpf[n_lpf]));
        end
        n_lpf = n_lpf + 1;
    end

    always @(posedge clk) if (!rst && out_valid && n_out < NS) begin
        if (ecg_out !== exp_out[n_out]) begin
            e_out = e_out + 1;
            if (e_out < 4) $display("final MISMATCH n=%0d got=%0d exp=%0d", n_out, ecg_out, $signed(exp_out[n_out]));
        end
        if (n_out >= 300 && n_out < 308)
            $display("%4d | %7d | %7d | %7d | %7d | %s", n_out, $signed(mem_in[n_out]), act_bw[n_out],
                     act_lpf[n_out], ecg_out, (ecg_out === exp_out[n_out]) ? "OK" : "MISMATCH");
        $fdisplay(fcsv, "%0d,%0d,%0d,%0d,%0d", n_out, $signed(mem_in[n_out]), act_bw[n_out],
                  act_lpf[n_out], ecg_out);
        n_out = n_out + 1;
    end

    integer cyc;
    initial begin
        $readmemh("ecg_in.hex",  mem_in);
        $readmemh("exp_bw.hex",  exp_bw);
        $readmemh("exp_lpf.hex", exp_lpf);
        $readmemh("exp_out.hex", exp_out);
        fcsv = $fopen("ecg_out.csv", "w");
        $fdisplay(fcsv, "n,input,after_baseline,after_lowpass,final");
        n_bw = 0; n_lpf = 0; n_out = 0; e_bw = 0; e_lpf = 0; e_out = 0;
        idx = 0; ecg_in = mem_in[0];
        rst = 1;
        repeat (4) @(posedge clk);
        rst = 0;

        $display("");
        $display("ECG noise removal, %0d samples, one every %0d clocks", NS, PERIOD);
        $display("latency in clocks: low-pass stage = %0d, smoothing stage = %0d", lpf_latency, sg_latency);
        $display("");
        $display("   n |   input | stage 1 | stage 2 |   final | check");
        $display("-----+---------+---------+---------+---------+------");

        cyc = 0;
        while (n_out < NS && cyc < (NS + 8) * PERIOD) begin
            @(posedge clk);
            cyc = cyc + 1;
        end
        $fclose(fcsv);

        $display("");
        $display("outputs received: stage 1 = %0d, stage 2 = %0d, final = %0d of %0d", n_bw, n_lpf, n_out, NS);
        $display("mismatches:       stage 1 = %0d, stage 2 = %0d, final = %0d", e_bw, e_lpf, e_out);
        if (n_out == NS && e_bw == 0 && e_lpf == 0 && e_out == 0)
            $display("tb_ecg: PASS (bit-exact against the Python model)");
        else
            $display("tb_ecg: FAIL");
        $finish;
    end
endmodule

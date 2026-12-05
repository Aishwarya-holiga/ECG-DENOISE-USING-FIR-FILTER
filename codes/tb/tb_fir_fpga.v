`timescale 1ns/1ps
// ============================================================================
//  tb_fir_fpga.v  -  self-checking testbench for fir_fpga.v
//
//  Run (Icarus Verilog):
//      iverilog -g2012 -o code.vvp fir_fpga.v tb_fir_fpga.v
//      vvp code.vvp
//
//  What it does
//    * Applies one stimulus: impulse, +127 step, -128 step, alternating
//      -128/+127, then random samples.
//    * Computes the expected y(n) = sum w(k)*x(n-k) in behavioural code.
//    * Checks 3 pipeline configurations of fir_fpga_top against it
//      (no pipeline / default FPGA setting / maximum pipeline), including the
//      latency and the y_valid flag.
//    * Prints the impulse response of the default configuration as a table.
// ============================================================================

// ---------------------------------------------------------------------------
// One monitored DUT instance (checks y_out and y_valid every clock)
// ---------------------------------------------------------------------------
module fir_monitor #(
    parameter [127:0] COEFFS = 128'h0,
    parameter PP = 1, WE = 2, RE = 5,
    parameter NS = 100,                  // number of stimulus samples
    parameter VERBOSE = 0,
    parameter [8*16-1:0] NAME = "cfg"
) (
    input                  clk,
    input                  rst,
    input  signed [7:0]    x_in,
    input  [15:0]          cyc,          // cycle counter (0 = first cycle after reset)
    input  [NS*20-1:0]     expv,         // expected outputs, 20 bits each
    output reg [31:0]      errors,
    output [7:0]           latency
);
    wire signed [19:0] y_out;
    wire               y_valid;

    fir_fpga_top #(.COEFFS(COEFFS), .PP(PP), .WE(WE), .RE(RE)) dut (
        .clk(clk), .rst(rst), .x_in(x_in),
        .y_out(y_out), .y_valid(y_valid), .latency(latency)
    );

    reg [19:0] e;
    initial errors = 0;

    // outputs are read at the posedge, before the registers update
    // (so they hold the value produced by the previous clock edge)
    always @(posedge clk) begin
        if (!rst && cyc >= 1) begin
            // valid flag must rise exactly when the first result arrives
            if (y_valid !== (cyc >= latency)) begin
                errors <= errors + 1;
                if (errors < 5) $display("[%0s] y_valid wrong at cycle %0d (got %b)", NAME, cyc, y_valid);
            end
            // result check
            if (cyc >= latency && (cyc - latency) < NS) begin
                e = expv[(cyc - latency)*20 +: 20];
                if (y_out !== e) begin
                    errors <= errors + 1;
                    if (errors < 5)
                        $display("[%0s] MISMATCH sample %0d: got %0d expected %0d",
                                 NAME, cyc - latency, y_out, $signed(e));
                end
                if (VERBOSE && (cyc - latency) < 16)
                    $display("%3d | %6d | %6d | %s",
                             cyc - latency, $signed(e), y_out,
                             (y_out === e) ? "OK" : "MISMATCH");
            end
        end
    end
endmodule

// ---------------------------------------------------------------------------
// Top-level testbench
// ---------------------------------------------------------------------------
module tb_fir_fpga;
    localparam [127:0] COEFFS = 128'hFE_FD_00_09_16_24_2E_32_32_2E_24_16_09_00_FD_FE;
    localparam NS    = 136;              // 16 + 20 + 20 + 20 + 60
    localparam NCYC  = NS + 40;          // run long enough to flush the deepest pipeline

    reg                 clk, rst;
    reg  signed [7:0]   x_in;
    reg  [15:0]         cyc;

    // ---- stimulus and expected output ----
    integer xs   [0:NS-1];
    integer cw   [0:15];
    reg [NS*20-1:0] expv;
    integer n, k, acc;
    reg signed [7:0] tmp;

    wire [31:0] e1, e2, e3;
    wire [7:0]  l1, l2, l3;

    // 1) no pipelining, 2) default FPGA setting, 3) maximum pipelining
    fir_monitor #(.COEFFS(COEFFS), .PP(0), .WE(0), .RE(0), .NS(NS), .NAME("no-pipe"))
        m1 (.clk(clk), .rst(rst), .x_in(x_in), .cyc(cyc), .expv(expv), .errors(e1), .latency(l1));
    fir_monitor #(.COEFFS(COEFFS), .PP(1), .WE(2), .RE(5), .NS(NS), .VERBOSE(1), .NAME("default"))
        m2 (.clk(clk), .rst(rst), .x_in(x_in), .cyc(cyc), .expv(expv), .errors(e2), .latency(l2));
    fir_monitor #(.COEFFS(COEFFS), .PP(1), .WE(1), .RE(2), .NS(NS), .NAME("max-pipe"))
        m3 (.clk(clk), .rst(rst), .x_in(x_in), .cyc(cyc), .expv(expv), .errors(e3), .latency(l3));

    initial clk = 0;
    always #5 clk = ~clk;                // 100 MHz

    initial begin
        // coefficients (signed)
        for (k = 0; k < 16; k = k + 1) begin
            tmp   = COEFFS[k*8 +: 8];
            cw[k] = tmp;
        end

        // stimulus
        for (n = 0; n < NS; n = n + 1) xs[n] = 0;
        xs[0] = 64;                                              // impulse (samples 0..15)
        for (n = 16; n < 36; n = n + 1) xs[n] = 127;             // positive step
        for (n = 36; n < 56; n = n + 1) xs[n] = -128;            // negative step
        for (n = 56; n < 76; n = n + 1) xs[n] = (n % 2) ? 127 : -128;  // alternating
        for (n = 76; n < NS; n = n + 1) xs[n] = $random % 128;   // random

        // expected output (zero history before sample 0)
        for (n = 0; n < NS; n = n + 1) begin
            acc = 0;
            for (k = 0; k < 16; k = k + 1)
                if (n - k >= 0) acc = acc + cw[k] * xs[n-k];
            expv[n*20 +: 20] = acc;
        end

        // reset
        rst = 1; x_in = 0; cyc = 0;
        repeat (3) @(negedge clk);

        $display("");
        $display("Impulse response of fir_fpga_top (default config, impulse = 64):");
        $display("  n | expected |  y_out | result       (y = 64 * w(n))");
        $display("----+----------+--------+-------");

        // run: at each negedge release reset / drive the next sample
        for (n = 0; n < NCYC; n = n + 1) begin
            rst  = 0;
            cyc  = n;
            x_in = (n < NS) ? xs[n] : 0;
            @(negedge clk);
        end

        $display("");
        $display("latency (cycles, input -> output):  no-pipe=%0d  default=%0d  max-pipe=%0d", l1, l2, l3);
        $display("errors: no-pipe=%0d  default=%0d  max-pipe=%0d", e1, e2, e3);
        if (e1 + e2 + e3 == 0)
            $display("tb_fir_fpga: PASS (3 configurations x %0d samples)", NS);
        else
            $display("tb_fir_fpga: FAIL");
        $finish;
    end
endmodule

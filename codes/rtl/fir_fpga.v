// ============================================================================
//  fir_fpga.v  -  ALL design code in one file (synthesizable, FPGA-ready)
//
//  16-tap, 8-bit signed FIR filter, 20-bit signed output.
//      y(n) = sum_{k=0..15} w(k) * x(n-k)
//
//  Architecture (after "Design of Very High-Speed Pipeline FIR Filter Through
//  Precise Critical Path Analysis"):
//      Booth encoder -> Wallace tree (taps) -> Wallace tree (sum of taps) -> RCA
//  with optional pipeline registers inside every block.
//
//  TOP MODULES: fir_fpga_top      (original streaming FIR, now width-generic)
//               ecg_denoise_top   (NEW: ECG noise removal, 3 cascaded stages)
//  Modules    : fa, booth_enc, wallace_tree, rca, mac_tap, fpff, fir_fpga_top,
//               fir_stage, baseline_removal, sample_tick, ecg_denoise_top
//
//  ECG NOISE REMOVAL (paper: Bakshi, Panigrahy, Das, iSES 2021)
//    noisy ECG -> baseline_removal -> fir_stage (38-tap low-pass) -> fir_stage (17-tap
//    Savitzky-Golay) -> denoised ECG.  Both FIR stages reuse the Booth / Wallace / RCA
//    core below (fpff). Samples are 16-bit (4096 = 1 mV), coefficients Q2.14, 360 Hz.
//
//  CHANGES TO THE ORIGINAL CODE (everything else in the file is unchanged)
//    [ECG CHANGE 1] fpff            : new port `en` gating the delay line (2 lines)
//    [ECG CHANGE 2] fir_fpga_top    : K, M, W are parameters; ports follow them; en tied to 1
//    [ECG CHANGE 3] new modules at the end of the file: fir_stage, baseline_removal,
//                   sample_tick, ecg_denoise_top
//    booth_enc, wallace_tree, rca, mac_tap and fa needed no change; they were already
//    generic in M, W and the number of taps.
//
//  ---------------------------------------------------------------------------
//  HOW TO USE ON AN FPGA (Vivado / Quartus / any tool)
//    1. Add this ONE file as a design source, set  fir_fpga_top  as top.
//    2. Add a clock constraint, e.g. Vivado .xdc (100 MHz example):
//         create_clock -period 10.000 -name clk [get_ports clk]
//         set_property PACKAGE_PIN <pin> [get_ports clk]     ;# your board's clock pin
//         set_property IOSTANDARD LVCMOS33 [get_ports {clk rst x_in[*] y_out[*] y_valid}]
//       Map x_in[7:0] to switches / an external ADC bus, y_out[19:0] to pins or an
//       ILA/VIO. The core has 8 + 20 + 3 I/O, so it fits any board.
//    3. Raise the clock until timing fails, then increase pipelining (see below).
//
//  PIPELINING (top-level parameters, all synthesizable)
//      PP : 1 = register after the Booth encoders
//      WE : register after every WE-th Wallace level (0 = none, 1 = max)
//      RE : register after every RE full adders of the final adder (0 = none)
//    Default PP=1, WE=2, RE=5  ->  good balance at roughly 100-200 MHz on a
//    7-series class FPGA. For higher clocks use WE=1, RE=2 (more registers).
//    Port `latency` reports the total input->output delay in clock cycles.
//
//  COEFFICIENTS: parameter COEFFS, 16 x 8-bit two's complement, w(0) in bits [7:0].
//    Default = symmetric low-pass FIR. Change them, or wire them to switches/RAM
//    by replacing the localparam usage in fir_fpga_top.
//
//  RESET: synchronous, active high. Clears the input register, delay line and
//    output register. Internal pipeline registers are NOT reset (saves area);
//    they flush by themselves, and `y_valid` stays low until the first real
//    result has reached the output.
// ============================================================================

`timescale 1ns/1ps

// ----------------------------------------------------------------------------
// Full adder
// ----------------------------------------------------------------------------
module fa (
    input  a,
    input  b,
    input  cin,
    output s,
    output cout
);
    assign s    = a ^ b ^ cin;
    assign cout = (a & b) | (a & cin) | (b & cin);
endmodule

// ----------------------------------------------------------------------------
// Radix-4 (modified) Booth encoder + partial-product generator
//   x, w : M-bit signed.   pp : M/2 partial products, each W bits (sign-extended,
//   already shifted).  sum(pp[i]) mod 2^W == x*w mod 2^W
// ----------------------------------------------------------------------------
module booth_enc #(
    parameter M = 8,
    parameter W = 20
) (
    input  [M-1:0]        x,
    input  [M-1:0]        w,
    output [(M/2)*W-1:0]  pp
);
    wire [W-1:0] xe  = {{(W-M){x[M-1]}}, x};      // x sign-extended
    wire [W-1:0] x2  = {xe[W-2:0], 1'b0};         //  2x
    wire [W-1:0] nx  = ~xe + 1'b1;                // -x
    wire [W-1:0] nx2 = ~x2 + 1'b1;                // -2x
    wire [M:0]   wx  = {w, 1'b0};                 // wx[0] acts as w[-1]

    genvar i;
    generate
        for (i = 0; i < M/2; i = i + 1) begin : g_pp
            wire [2:0]   t = wx[2*i +: 3];        // {w[2i+1], w[2i], w[2i-1]}
            reg  [W-1:0] d;
            always @* begin
                case (t)
                    3'b000, 3'b111: d = {W{1'b0}};
                    3'b001, 3'b010: d = xe;
                    3'b011:         d = x2;
                    3'b100:         d = nx2;
                    default:        d = nx;       // 101, 110
                endcase
            end
            assign pp[i*W +: W] = d << (2*i);
        end
    endgenerate
endmodule

// ----------------------------------------------------------------------------
// Wallace tree: N rows of W bits -> 2 rows (s, c),  (s + c) mod 2^W = sum of rows
//   Non-recursive (works in every synthesis tool). Requires N >= 2.
//   A register bank follows every EVERY-th level (global level number =
//   LVL + local level + 1). EVERY = 0 -> purely combinational.
// ----------------------------------------------------------------------------
module wallace_tree #(
    parameter N     = 4,
    parameter W     = 20,
    parameter LVL   = 0,
    parameter EVERY = 0
) (
    input              clk,
    input  [N*W-1:0]   rows,
    output [W-1:0]     s,
    output [W-1:0]     c
);
    // rows remaining after l levels of 3:2 reduction
    function integer rows_at(input integer n0, input integer l);
        integer i, nn;
        begin
            nn = n0;
            for (i = 0; i < l; i = i + 1)
                if (nn > 2) nn = nn - nn / 3;
            rows_at = nn;
        end
    endfunction

    function integer n_levels(input integer n0);
        integer nn, cnt;
        begin
            nn = n0; cnt = 0;
            while (nn > 2) begin nn = nn - nn / 3; cnt = cnt + 1; end
            n_levels = cnt;
        end
    endfunction

    localparam L = n_levels(N);

    wire [N*W-1:0] lv [0:L];                       // lv[l] = rows entering level l
    assign lv[0] = rows;

    genvar l, gi, bi, ri;
    generate
        for (l = 0; l < L; l = l + 1) begin : g_lvl
            localparam NI    = rows_at(N, l);      // rows in
            localparam NO    = rows_at(N, l + 1);  // rows out
            localparam G     = NI / 3;             // full-adder rows
            localparam R     = NI % 3;             // rows passed through
            localparam DOREG = (EVERY > 0) ? (((LVL + l + 1) % EVERY) == 0) : 0;

            wire [N*W-1:0] comb;

            for (gi = 0; gi < G; gi = gi + 1) begin : g_row
                wire [W-1:0] sum_w, cy_w;
                for (bi = 0; bi < W; bi = bi + 1) begin : g_bit
                    fa u_fa (
                        .a   (lv[l][(3*gi    )*W + bi]),
                        .b   (lv[l][(3*gi + 1)*W + bi]),
                        .cin (lv[l][(3*gi + 2)*W + bi]),
                        .s   (sum_w[bi]),
                        .cout(cy_w[bi])
                    );
                end
                assign comb[(2*gi    )*W +: W] = sum_w;
                assign comb[(2*gi + 1)*W +: W] = {cy_w[W-2:0], 1'b0};  // carries weigh 2x
            end

            for (ri = 0; ri < R; ri = ri + 1) begin : g_pass
                assign comb[(2*G + ri)*W +: W] = lv[l][(3*G + ri)*W +: W];
            end

            if (NO * W < N * W) begin : g_zero
                assign comb[N*W-1 : NO*W] = {(N*W - NO*W){1'b0}};
            end

            if (DOREG) begin : g_reg
                reg [N*W-1:0] q;
                always @(posedge clk) q <= comb;
                assign lv[l + 1] = q;
            end else begin : g_noreg
                assign lv[l + 1] = comb;
            end
        end
    endgenerate

    assign s = lv[L][W-1:0];
    assign c = lv[L][2*W-1:W];
endmodule

// ----------------------------------------------------------------------------
// Ripple carry adder, W bits (wraps mod 2^W)
//   EVERY = 0 : combinational.   EVERY = n : register after every n full adders,
//   latency = ceil(W/n) clock cycles.
// ----------------------------------------------------------------------------
module rca #(
    parameter W     = 20,
    parameter EVERY = 0
) (
    input              clk,
    input  [W-1:0]     a,
    input  [W-1:0]     b,
    output [W-1:0]     sum
);
    generate
        if (EVERY == 0) begin : g_comb
            wire [W:0] cy;
            assign cy[0] = 1'b0;
            genvar i;
            for (i = 0; i < W; i = i + 1) begin : g_fa
                fa u_fa (.a(a[i]), .b(b[i]), .cin(cy[i]), .s(sum[i]), .cout(cy[i+1]));
            end
        end else begin : g_pipe
            localparam NS = (W + EVERY - 1) / EVERY;      // pipeline stages

            reg [NS*W-1:0] QA, QB, QS;                    // per-stage registers
            reg [NS-1:0]   QC;

            genvar st, k;
            for (st = 0; st < NS; st = st + 1) begin : g_st
                wire [W-1:0] ia, ib, is;                  // stage inputs
                wire         ic;
                if (st == 0) begin : g_first
                    assign ia = a;
                    assign ib = b;
                    assign is = {W{1'b0}};
                    assign ic = 1'b0;
                end else begin : g_next
                    assign ia = QA[(st-1)*W +: W];
                    assign ib = QB[(st-1)*W +: W];
                    assign is = QS[(st-1)*W +: W];
                    assign ic = QC[st-1];
                end

                wire [W-1:0] ts;                          // sum bits after this stage
                wire [W:0]   cc;                          // carries inside this stage
                assign cc[st*EVERY] = ic;

                for (k = 0; k < W; k = k + 1) begin : g_bit
                    if (k >= st*EVERY && k < (st+1)*EVERY) begin : g_fa
                        fa u_fa (.a(ia[k]), .b(ib[k]), .cin(cc[k]), .s(ts[k]), .cout(cc[k+1]));
                    end else begin : g_hold
                        assign ts[k] = is[k];             // bit already computed earlier
                    end
                end

                wire co = cc[((st+1)*EVERY > W) ? W : (st+1)*EVERY];   // carry out of this stage

                always @(posedge clk) begin
                    QA[st*W +: W] <= ia;
                    QB[st*W +: W] <= ib;
                    QS[st*W +: W] <= ts;
                    QC[st]        <= co;
                end
            end

            assign sum = QS[(NS-1)*W +: W];
        end
    endgenerate
endmodule

// ----------------------------------------------------------------------------
// One FIR tap: Booth encoder -> (optional PP register) -> first-stage Wallace tree
//   Output in carry-save form: (s + c) mod 2^W == x*w mod 2^W
// ----------------------------------------------------------------------------
module mac_tap #(
    parameter M     = 8,
    parameter W     = 20,
    parameter PP    = 0,
    parameter EVERY = 0
) (
    input            clk,
    input  [M-1:0]   x,
    input  [M-1:0]   w,
    output [W-1:0]   s,
    output [W-1:0]   c
);
    localparam NP = M / 2;
    wire [NP*W-1:0] pp_c;
    wire [NP*W-1:0] pp_o;

    booth_enc #(.M(M), .W(W)) u_booth (.x(x), .w(w), .pp(pp_c));

    generate
        if (PP != 0) begin : g_ppreg
            reg [NP*W-1:0] q;
            always @(posedge clk) q <= pp_c;
            assign pp_o = q;
        end else begin : g_noppreg
            assign pp_o = pp_c;
        end
    endgenerate

    wallace_tree #(.N(NP), .W(W), .LVL(0), .EVERY(EVERY)) u_wrt1 (
        .clk(clk), .rows(pp_o), .s(s), .c(c)
    );
endmodule

// ----------------------------------------------------------------------------
// Full-parallel pipelined FIR filter core (FPFF)
//   K x [Booth -> Wallace] -> 2nd Wallace -> RCA.   Coefficients w are static.
//   `lat` = clock cycles from x_in to y (constant).
//   [ECG CHANGE 1] new input `en`: the delay line shifts only when en = 1.
//   Tie en to 1'b1 for the original one-sample-per-clock streaming behaviour; drive it
//   with a sample strobe when samples arrive slower than the clock (ECG: 360 Hz).
// ----------------------------------------------------------------------------
module fpff #(
    parameter K  = 16,
    parameter M  = 8,
    parameter W  = 20,     // = 2*M + log2(K)
    parameter PP = 0,
    parameter WE = 0,
    parameter RE = 0
) (
    input                clk,
    input                rst,
    input                en,      // [ECG CHANGE 1] delay-line shift enable
    input  [M-1:0]       x_in,
    input  [K*M-1:0]     w,
    output [W-1:0]       y,
    output [7:0]         lat
);
    localparam NP = M / 2;

    function integer lv(input integer n);            // levels needed for n rows
        integer nn, cnt;
        begin
            nn = n; cnt = 0;
            while (nn > 2) begin nn = nn - nn / 3; cnt = cnt + 1; end
            lv = cnt;
        end
    endfunction

    function integer rl(input integer n, input integer start, input integer every);
        integer nn, lvl, cnt;                        // registers inside a tree
        begin
            nn = n; lvl = start; cnt = 0;
            while (nn > 2) begin
                nn  = nn - nn / 3;
                lvl = lvl + 1;
                if (every > 0) if ((lvl % every) == 0) cnt = cnt + 1;
            end
            rl = cnt;
        end
    endfunction

    localparam LV1  = lv(NP);
    localparam LRCA = (RE > 0) ? ((W + RE - 1) / RE) : 0;
    localparam LAT  = PP + rl(NP, 0, WE) + rl(2*K, LV1, WE) + LRCA;
    assign lat = LAT;

    // ---- delay line: xs[k] = x(n-k) ----
    reg [M-1:0] xd [1:K-1];
    integer j;
    always @(posedge clk) begin
        if (rst) begin
            for (j = 1; j < K; j = j + 1) xd[j] <= {M{1'b0}};
        end else if (en) begin                       // [ECG CHANGE 1] was: } else begin
            xd[1] <= x_in;
            for (j = 2; j < K; j = j + 1) xd[j] <= xd[j-1];
        end
    end

    wire [M-1:0] xs [0:K-1];
    assign xs[0] = x_in;
    genvar k;
    generate
        for (k = 1; k < K; k = k + 1) begin : g_xs
            assign xs[k] = xd[k];
        end
    endgenerate

    // ---- K taps ----
    wire [2*K*W-1:0] rows;
    generate
        for (k = 0; k < K; k = k + 1) begin : g_tap
            mac_tap #(.M(M), .W(W), .PP(PP), .EVERY(WE)) u_tap (
                .clk(clk),
                .x  (xs[k]),
                .w  (w[k*M +: M]),
                .s  (rows[(2*k    )*W +: W]),
                .c  (rows[(2*k + 1)*W +: W])
            );
        end
    endgenerate

    // ---- second Wallace tree + final adder ----
    wire [W-1:0] s2, c2;
    wallace_tree #(.N(2*K), .W(W), .LVL(LV1), .EVERY(WE)) u_wrt2 (
        .clk(clk), .rows(rows), .s(s2), .c(c2)
    );

    rca #(.W(W), .EVERY(RE)) u_rca (.clk(clk), .a(s2), .b(c2), .sum(y));
endmodule
// ============================================================================
//  TOP MODULE FOR THE FPGA  (original streaming FIR filter)
//    - registered input, registered output (clean timing at the pins)
//    - fixed coefficients (parameter COEFFS)
//    - y_valid goes high when the first real result reaches y_out
//
//  [ECG CHANGE 2] K, M and W are now parameters and the port widths follow them.
//  The defaults (K=16, M=8, W=20) give exactly the original 8-bit, 16-tap filter,
//  so tb_fir_fpga.v still passes unchanged.
// ============================================================================
module fir_fpga_top #(
    parameter K = 16,                          // number of taps
    parameter M = 8,                           // input / coefficient width (even)
    parameter W = 2*M + $clog2(K),             // output width
    // w(K-1) ... w(0), M-bit two's complement, w(0) in the lowest M bits
    // default (K=16, M=8): symmetric low-pass  -2 -3 0 9 22 36 46 50 50 46 36 22 9 0 -3 -2
    parameter [K*M-1:0] COEFFS = 128'hFE_FD_00_09_16_24_2E_32_32_2E_24_16_09_00_FD_FE,
    parameter PP = 1,
    parameter WE = 2,
    parameter RE = 5
) (
    input                    clk,
    input                    rst,        // synchronous, active high
    input  signed [M-1:0]    x_in,       // input sample (two's complement)
    output reg signed [W-1:0] y_out,     // filtered output (two's complement)
    output reg               y_valid,    // 1 = y_out is a valid result
    output [7:0]             latency     // total clock cycles x_in -> y_out
);
    wire [7:0]   core_lat;
    wire [W-1:0] y_core;
    reg  [M-1:0] x_r;
    reg  [7:0]   vcnt;

    fpff #(.K(K), .M(M), .W(W), .PP(PP), .WE(WE), .RE(RE)) u_core (
        .clk(clk), .rst(rst), .en(1'b1), .x_in(x_r), .w(COEFFS), .y(y_core), .lat(core_lat)
    );

    wire [7:0] total_lat = core_lat + 8'd2;      // + input reg + output reg
    assign latency = total_lat;

    always @(posedge clk) begin
        if (rst) begin
            x_r     <= {M{1'b0}};
            y_out   <= {W{1'b0}};
            vcnt    <= 8'd0;
            y_valid <= 1'b0;
        end else begin
            x_r   <= x_in;
            y_out <= y_core;
            if (vcnt != 8'hFF) vcnt <= vcnt + 8'd1;
            y_valid <= (vcnt >= total_lat - 8'd1);
        end
    end
endmodule

// ============================================================================
//  [ECG CHANGE 3a]  fir_stage : one sample-rate FIR stage built on the fpff core
//
//  One input sample arrives with in_valid = 1 (at most once every `latency + 1`
//  clocks). The pipelined Booth / Wallace / RCA core keeps running on every clock;
//  only its delay line is gated, so it advances once per sample. After `latency`
//  clocks out_valid pulses together with the result.
//
//  The core output has 2*M + log2(K) bits. It is rounded, shifted right by FRAC
//  (coefficients are Qx.FRAC) and saturated back to M bits.
//
//  y[n] = sat( ( sum_k COEFFS(k) * x[n-k] + 2^(FRAC-1) ) >>> FRAC ),  x[negative] = 0
// ============================================================================
module fir_stage #(
    parameter K    = 38,
    parameter M    = 16,
    parameter FRAC = 14,
    parameter W    = 2*M + $clog2(K),
    parameter [K*M-1:0] COEFFS = {K*M{1'b0}},
    parameter PP = 1,
    parameter WE = 2,
    parameter RE = 5
) (
    input                     clk,
    input                     rst,
    input                     in_valid,      // 1 for one clock per sample
    input  signed [M-1:0]     x_in,          // must be stable while in_valid = 1
    output                    out_valid,     // 1 for one clock per result
    output reg signed [M-1:0] y_out,
    output [7:0]              latency        // clocks from the in_valid edge to out_valid
);
    wire [7:0]          core_lat;
    wire signed [W-1:0] y_core;
    reg  [M-1:0]        x_r;
    reg  [63:0]         vp;                  // in_valid delayed through the pipeline

    fpff #(.K(K), .M(M), .W(W), .PP(PP), .WE(WE), .RE(RE)) u_core (
        .clk(clk), .rst(rst), .en(in_valid), .x_in(x_r), .w(COEFFS), .y(y_core), .lat(core_lat)
    );

    // hold the sample; the delay line shifts on the same edge (en = in_valid)
    always @(posedge clk) begin
        if (rst) x_r <= {M{1'b0}};
        else if (in_valid) x_r <= x_in;
    end

    // valid marker follows the data through the core (core_lat is a constant, max 62)
    always @(posedge clk) begin
        if (rst) vp <= 64'd0;
        else     vp <= {vp[62:0], in_valid};
    end
    wire [5:0] vi = core_lat[5:0] + 6'd1;
    assign out_valid = vp[vi];
    assign latency   = core_lat + 8'd1;

    // round, shift, saturate
    localparam signed [W-1:0] HALF = 1 << (FRAC - 1);
    localparam signed [W-1:0] MAXV = (1 << (M - 1)) - 1;
    localparam signed [W-1:0] MINV = -(1 << (M - 1));
    wire signed [W-1:0] rnd = y_core + HALF;
    wire signed [W-1:0] shf = rnd >>> FRAC;

    always @(posedge clk) begin
        if (rst) y_out <= {M{1'b0}};
        else     y_out <= (shf > MAXV) ? MAXV[M-1:0] :
                          (shf < MINV) ? MINV[M-1:0] : shf[M-1:0];
    end
endmodule

// ============================================================================
//  [ECG CHANGE 3b]  baseline_removal : stage 1
//
//  y[n] = x[n - N/2] - MA[n],   MA[n] = (1/N) * sum_{k=0..N-1} x[n-k],   N = 2^LOGN
//
//  The moving average is a running sum (S += x[n] - x[n-N]), so there is no
//  multiplier and no division (just a rounded shift). The N/2 delay lines the
//  signal up with the average, which has a group delay of about N/2 samples.
//  N = 256 at 360 Hz gives a cut-off of about 0.7 Hz, below the 1 Hz baseline limit.
//
//  The sample memory is a small RAM (distributed RAM / SRL in an FPGA). It is cleared
//  at configuration; after a reset the fill counter treats it as empty, so results
//  after reset are exact. out_valid is in_valid delayed by one clock.
// ============================================================================
module baseline_removal #(
    parameter M    = 16,
    parameter LOGN = 8
) (
    input                     clk,
    input                     rst,
    input                     in_valid,
    input  signed [M-1:0]     x_in,
    output reg                out_valid,
    output reg signed [M-1:0] y_out
);
    localparam N  = 1 << LOGN;
    localparam SW = M + LOGN;                    // width of the running sum

    reg signed [M-1:0]  mem [0:N-1];
    reg [LOGN-1:0]      p;                       // write pointer: slot p holds x[n-N]
    reg [LOGN:0]        cnt;                     // samples stored, saturates at N
    reg signed [SW-1:0] s;                       // sum of the previous N samples

    integer i;
    initial for (i = 0; i < N; i = i + 1) mem[i] = {M{1'b0}};

    wire                full   = cnt[LOGN];                    // cnt == N
    wire                half_ok = full | cnt[LOGN-1];          // cnt >= N/2
    wire [LOGN-1:0]     pm     = p + (N / 2);                  // slot of x[n - N/2]
    wire signed [M-1:0] oldest = full    ? mem[p]  : {M{1'b0}};   // x[n-N]
    wire signed [M-1:0] mid    = half_ok ? mem[pm] : {M{1'b0}};   // x[n-N/2]

    wire signed [SW-1:0] s_new = s + x_in - oldest;
    wire signed [SW-1:0] ma    = (s_new + (N / 2)) >>> LOGN;      // rounded average
    wire signed [SW-1:0] diff  = mid - ma;

    localparam signed [SW-1:0] MAXV = (1 << (M - 1)) - 1;
    localparam signed [SW-1:0] MINV = -(1 << (M - 1));

    always @(posedge clk) begin
        out_valid <= 1'b0;
        if (rst) begin
            p     <= {LOGN{1'b0}};
            cnt   <= {(LOGN+1){1'b0}};
            s     <= {SW{1'b0}};
            y_out <= {M{1'b0}};
        end else if (in_valid) begin
            mem[p] <= x_in;
            p      <= p + 1'b1;
            if (!full) cnt <= cnt + 1'b1;
            s      <= s_new;
            y_out  <= (diff > MAXV) ? MAXV[M-1:0] :
                      (diff < MINV) ? MINV[M-1:0] : diff[M-1:0];
            out_valid <= 1'b1;
        end
    end
endmodule

// ============================================================================
//  [ECG CHANGE 3c]  sample_tick : one-clock strobe at the ECG sampling rate
//  (100 MHz / 360 Hz -> one pulse every 277,777 clocks). Drive in_valid with it
//  and present the new sample on ecg_in while tick is high.
// ============================================================================
module sample_tick #(
    parameter CLK_HZ = 100_000_000,
    parameter FS     = 360
) (
    input      clk,
    input      rst,
    output reg tick
);
    localparam DIV = CLK_HZ / FS;
    reg [$clog2(DIV)-1:0] cnt;
    always @(posedge clk) begin
        if (rst) begin
            cnt  <= 0;
            tick <= 1'b0;
        end else begin
            tick <= (cnt == DIV - 1);
            cnt  <= (cnt == DIV - 1) ? 0 : cnt + 1'b1;
        end
    end
endmodule

// ============================================================================
//  [ECG CHANGE 3d]  ecg_denoise_top : complete ECG noise-removal chain
//
//   ecg_in -> baseline_removal -> fir_stage (38-tap low-pass) -> fir_stage (17-tap SG)
//          -> ecg_out
//
//  Format: 16-bit signed samples (4096 counts = 1 mV), coefficients Q2.14, fs = 360 Hz.
//  Total delay 154.5 samples (128 + 18.5 + 8), about 0.43 s.
//  Samples must be at least `max(lpf_latency, sg_latency) + 2` clocks apart.
//  bw_out / lpf_out are the intermediate signals, handy for plots and debugging.
// ============================================================================
module ecg_denoise_top #(
    parameter PP = 1,
    parameter WE = 2,
    parameter RE = 5
) (
    input                 clk,
    input                 rst,
    input                 in_valid,          // one pulse per ECG sample
    input  signed [15:0]  ecg_in,

    output                out_valid,         // one pulse per denoised sample
    output signed [15:0]  ecg_out,
    output                bw_valid,
    output signed [15:0]  bw_out,            // after stage 1 (baseline removed)
    output                lpf_valid,
    output signed [15:0]  lpf_out,           // after stage 2 (low-pass)
    output [7:0]          lpf_latency,
    output [7:0]          sg_latency
);
    localparam [38*16-1:0] LPF_COEFFS = {
        16'hfebf,  // w(37) = -321
        16'hfe35,  // w(36) = -459
        16'h0018,  // w(35) = 24
        16'hff97,  // w(34) = -105
        16'h00cc,  // w(33) = 204
        16'h00f9,  // w(32) = 249
        16'h0161,  // w(31) = 353
        16'h00f7,  // w(30) = 247
        16'h003f,  // w(29) = 63
        16'hff1a,  // w(28) = -230
        16'hfe12,  // w(27) = -494
        16'hfd7c,  // w(26) = -644
        16'hfdd0,  // w(25) = -560
        16'hff3a,  // w(24) = -198
        16'h01b1,  // w(23) = 433
        16'h04d6,  // w(22) = 1238
        16'h0814,  // w(21) = 2068
        16'h0abe,  // w(20) = 2750
        16'h0c3f,  // w(19) = 3135
        16'h0c3f,  // w(18) = 3135
        16'h0abe,  // w(17) = 2750
        16'h0814,  // w(16) = 2068
        16'h04d6,  // w(15) = 1238
        16'h01b1,  // w(14) = 433
        16'hff3a,  // w(13) = -198
        16'hfdd0,  // w(12) = -560
        16'hfd7c,  // w(11) = -644
        16'hfe12,  // w(10) = -494
        16'hff1a,  // w(9) = -230
        16'h003f,  // w(8) = 63
        16'h00f7,  // w(7) = 247
        16'h0161,  // w(6) = 353
        16'h00f9,  // w(5) = 249
        16'h00cc,  // w(4) = 204
        16'hff97,  // w(3) = -105
        16'h0018,  // w(2) = 24
        16'hfe35,  // w(1) = -459
        16'hfebf  // w(0) = -321
    };

    localparam [17*16-1:0] SG_COEFFS = {
        16'h02f9,  // w(16) = 761
        16'hfd07,  // w(15) = -761
        16'hfc0a,  // w(14) = -1014
        16'hfe37,  // w(13) = -457
        16'h020f,  // w(12) = 527
        16'h0653,  // w(11) = 1619
        16'h0a0f,  // w(10) = 2575
        16'h0c93,  // w(9) = 3219
        16'h0d75,  // w(8) = 3445
        16'h0c93,  // w(7) = 3219
        16'h0a0f,  // w(6) = 2575
        16'h0653,  // w(5) = 1619
        16'h020f,  // w(4) = 527
        16'hfe37,  // w(3) = -457
        16'hfc0a,  // w(2) = -1014
        16'hfd07,  // w(1) = -761
        16'h02f9  // w(0) = 761
    };

    baseline_removal #(.M(16), .LOGN(8)) u_baseline (
        .clk(clk), .rst(rst), .in_valid(in_valid), .x_in(ecg_in),
        .out_valid(bw_valid), .y_out(bw_out)
    );

    fir_stage #(.K(38), .M(16), .FRAC(14), .COEFFS(LPF_COEFFS), .PP(PP), .WE(WE), .RE(RE)) u_lpf (
        .clk(clk), .rst(rst), .in_valid(bw_valid), .x_in(bw_out),
        .out_valid(lpf_valid), .y_out(lpf_out), .latency(lpf_latency)
    );

    fir_stage #(.K(17), .M(16), .FRAC(14), .COEFFS(SG_COEFFS), .PP(PP), .WE(WE), .RE(RE)) u_sg (
        .clk(clk), .rst(rst), .in_valid(lpf_valid), .x_in(lpf_out),
        .out_valid(out_valid), .y_out(ecg_out), .latency(sg_latency)
    );
endmodule

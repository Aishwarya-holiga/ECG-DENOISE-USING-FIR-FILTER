# Run both self-checking Icarus Verilog testbenches from the organized code/ directory
$ErrorActionPreference = "Stop"

$scriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$vecDir    = Join-Path $scriptDir "vectors"
$rtlFile   = Join-Path $scriptDir "rtl\fir_fpga.v"
$tbEcg     = Join-Path $scriptDir "tb\tb_ecg.v"
$tbOrig    = Join-Path $scriptDir "tb\tb_fir_fpga.v"

Push-Location $vecDir
try {
    Write-Host "=== Running original streaming FIR regression (tb_fir_fpga.v) ===" -ForegroundColor Cyan
    iverilog -g2012 -o orig.vvp $rtlFile $tbOrig
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    vvp orig.vvp
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

    Write-Host "`n=== Running 3-stage bit-exact ECG denoising testbench (tb_ecg.v) ===" -ForegroundColor Cyan
    iverilog -g2012 -o ecg.vvp $rtlFile $tbEcg
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    vvp ecg.vvp
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
finally {
    Remove-Item -Force -ErrorAction SilentlyContinue "orig.vvp", "ecg.vvp", "ecg_out.csv"
    Pop-Location
}

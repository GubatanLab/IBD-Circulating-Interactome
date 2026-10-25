$ErrorActionPreference = 'Stop'
$runtime = Join-Path (Get-Location) 'communication_programs_20261016/runtime/Scripts/python.exe'
$analysisRoot = Join-Path (Get-Location) 'updated_downstream_BH_20261020'
if (-not (Test-Path -LiteralPath (Join-Path $analysisRoot 'inputs/expression_complete.txt'))) {
    throw 'Expression export must finish before running downstream analyses.'
}
$steps = @('interaction_scores', 'features', 'analyze', 'networks_enrichment', 'validate_summarize', 'validate_current', 'annotate_prior_evidence', 'integrate_native_evidence', 'summarize_current', 'report_figures')
foreach ($step in $steps) {
    Write-Output "Running $step"
    & $runtime (Join-Path $analysisRoot "scripts/$step.py") *> (Join-Path $analysisRoot "logs/$step.log")
    if ($LASTEXITCODE -ne 0) {
        Get-Content -LiteralPath (Join-Path $analysisRoot "logs/$step.log") -Tail 25
        throw "$step failed with exit code $LASTEXITCODE"
    }
    Write-Output "Completed $step"
}

$ErrorActionPreference = 'Continue'
$analysisRoot = Join-Path (Get-Location) 'native_updated_annotations_20261019'
$rExecutable = 'C:\Program Files\R\R-4.5.3\bin\Rscript.exe'
$comparisons = Import-Csv (Join-Path $analysisRoot 'inputs\Requested_comparisons.csv') | Sort-Object {[int]$_.n_patients}
foreach ($comparison in $comparisons) {
    foreach ($phase in @('prepare', 'model')) {
        $run = $comparison.run_id
        Write-Output "BEGIN $run $phase"
        $analysisLog = Join-Path $analysisRoot ('logs\' + $run + '_' + $phase + '.log')
        & $rExecutable (Join-Path $analysisRoot 'scripts\run_native.R') $phase $run *> $analysisLog
        if ($LASTEXITCODE -ne 0) { throw "$run $phase failed: see $analysisLog" }
        Write-Output "COMPLETE $run $phase"
    }
}
& $rExecutable (Join-Path $analysisRoot 'scripts\validate_native_outputs.R') *> (Join-Path $analysisRoot 'logs\validation.log')
if ($LASTEXITCODE -ne 0) { throw 'Output validation failed' }
& $rExecutable (Join-Path $analysisRoot 'scripts\validate_native_equivalence.R') *> (Join-Path $analysisRoot 'logs\native_equivalence.log')
if ($LASTEXITCODE -ne 0) { throw 'Native equivalence validation failed' }
Write-Output 'ALL NATIVE COMPARISONS AND VALIDATIONS COMPLETE'

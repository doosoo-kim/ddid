[CmdletBinding()]
param(
    [Parameter(Mandatory=$true)][string]$StataPath,
    [Parameter(Mandatory=$true)][string]$JobDir,
    [Parameter(Mandatory=$true)][ValidateRange(1,32767)][int]$Workers,
    [ValidateRange(1,2147483647)][int]$TimeoutSeconds=3600
)
$ErrorActionPreference='Stop'
$ddidProcesses=[System.Collections.Generic.List[System.Diagnostics.Process]]::new()
$ddidFinished=$false
try {
    $ddidRoot=(Resolve-Path -LiteralPath $JobDir).Path
    $ddidExecutable=(Resolve-Path -LiteralPath $StataPath).Path
    if (-not (Test-Path -LiteralPath (Join-Path $ddidRoot 'READY.dta'))) {
        throw 'The ddid directory has no completed preparation marker.'
    }
    for ($ddidWorker=1; $ddidWorker -le $Workers; $ddidWorker++) {
        $ddidScript=Join-Path $ddidRoot ("worker_{0}.do" -f $ddidWorker)
        if (-not (Test-Path -LiteralPath $ddidScript)) { throw "Missing worker script: $ddidScript" }
        $ddidArguments='/e do "'+$ddidScript+'"'
        $ddidProcess=Start-Process -FilePath $ddidExecutable -ArgumentList $ddidArguments -WorkingDirectory $ddidRoot -WindowStyle Hidden -PassThru
        $ddidProcesses.Add($ddidProcess)
    }
    $ddidDeadline=[DateTime]::UtcNow.AddSeconds($TimeoutSeconds)
    do {
        $ddidRunning=$false
        foreach ($ddidProcess in $ddidProcesses) {
            if (-not $ddidProcess.HasExited) { $ddidRunning=$true }
        }
        if (-not $ddidRunning) { break }
        if ([DateTime]::UtcNow -gt $ddidDeadline) { throw "Workers exceeded timeout of $TimeoutSeconds seconds." }
        $ddidFailure=Get-ChildItem -LiteralPath $ddidRoot -Filter 'draw_*.failed.dta' -File | Select-Object -First 1
        if ($null -ne $ddidFailure) { throw "A bootstrap replication failed: $($ddidFailure.Name). Inspect its worker log." }
        Start-Sleep -Milliseconds 200
    } while ($true)
    for ($ddidWorker=1; $ddidWorker -le $Workers; $ddidWorker++) {
        $ddidMarker=Join-Path $ddidRoot ("worker_{0}.done" -f $ddidWorker)
        if (-not (Test-Path -LiteralPath $ddidMarker)) { throw "Worker $ddidWorker exited without a completion marker. Inspect worker_$ddidWorker.log." }
    }
    [IO.File]::WriteAllText((Join-Path $ddidRoot 'launch.done'),"0.8.1-20261130`ncomplete`n")
    $ddidFinished=$true
}
catch {
    $ddidError=$_.Exception.Message
    if (Test-Path -LiteralPath $JobDir -PathType Container) {
        [IO.File]::WriteAllText((Join-Path $JobDir 'launch.error.txt'),$ddidError)
    }
    Write-Error -Message $ddidError -ErrorAction Continue
}
finally {
    if (-not $ddidFinished) {
        foreach ($ddidProcess in $ddidProcesses) {
            if (-not $ddidProcess.HasExited) {
                try { $ddidProcess.Kill() } catch { }
            }
        }
    }
    foreach ($ddidProcess in $ddidProcesses) { $ddidProcess.Dispose() }
}
if (-not $ddidFinished) { exit 1 }
exit 0

$pythonCommand=$env:PYTHON
if (-not $pythonCommand) {
    $pythonCommand='python'
}
& $pythonCommand (Join-Path $PSScriptRoot 'run.py') @args
exit $LASTEXITCODE

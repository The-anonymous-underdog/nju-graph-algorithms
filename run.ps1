$pythonCommand=$env:PYTHON
if (-not $pythonCommand) {
    $pythonCommand='python'
}
$entryPoint=Join-Path $PSScriptRoot 'run.py'
if($MyInvocation.ExpectingInput){
    $input | & $pythonCommand $entryPoint @args
}else{
    & $pythonCommand $entryPoint @args
}
exit $LASTEXITCODE

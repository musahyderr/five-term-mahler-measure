# Build five-term.pdf with pdflatex (two passes for cross-references).
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot
pdflatex -interaction=nonstopmode -halt-on-error five-term.tex
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
pdflatex -interaction=nonstopmode -halt-on-error five-term.tex
exit $LASTEXITCODE

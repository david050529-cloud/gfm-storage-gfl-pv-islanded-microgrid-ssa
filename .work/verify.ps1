param([string]$FileName)
$ErrorActionPreference = 'Stop'
$src = (Resolve-Path -LiteralPath $FileName).Path
$output = Join-Path (Get-Location) '.work/check.pdf'
$word = New-Object -ComObject Word.Application
$word.Visible = $false
$word.DisplayAlerts = 0
try {
  $doc = $word.Documents.Open($src,$false,$true,$false)
  $doc.ExportAsFixedFormat($output,17)
  $doc.Close(0)
} finally {
  $word.Quit(0)
}
pdftoppm -png -r 93 $output .work/page

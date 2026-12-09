param([string]$Python = "python", [int]$Port = 8870, [string]$Root = "")
$ErrorActionPreference = 'Stop'
if (-not $Root) { $Root = Join-Path $PSScriptRoot 'runs/scout' }
& $Python -m medchem_scout.scout.server --root $Root --port $Port

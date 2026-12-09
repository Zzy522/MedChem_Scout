param([switch]$Execute)
$ErrorActionPreference = 'Stop'
$taskRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
$outputRoot = Join-Path $taskRoot 'outputs'
$latestRoot = Join-Path $outputRoot 'MedChemAgent_FINAL_20260917'
$namedTargets = @(
 'MedChemAgent_figure_package_20260917/01_main_text/Figure_01_system_and_benchmark',
 'MedChemAgent_figure_package_20260917/01_main_text/Figure_02_end_to_end_performance',
 'MedChemAgent_figure_package_20260917/01_main_text/Figure_03_structure_resolution',
 'MedChemAgent_figure_package_20260917/01_main_text/Figure_04_expert_rules',
 'MedChemAgent_figure_package_20260917/01_main_text/Figure_05_biominer_comparison',
 'MedChemAgent_figure_package_20260917/02_supporting_information',
 'MedChemAgent_figure_package_20260917/99_archive_do_not_use/pre_gold_v3',
 'MedChemAgent_manuscript_complete_20260910/01_main_figures',
 'MedChemAgent_manuscript_complete_20260910/02_supplementary_figures'
)
$targets = [System.Collections.Generic.List[string]]::new()
foreach ($name in $namedTargets) {
 $candidate = Join-Path $outputRoot $name
 if (Test-Path -LiteralPath $candidate) { $targets.Add((Resolve-Path -LiteralPath $candidate).Path) }
}
$oldCombined = Join-Path $outputRoot 'MedChemAgent_v4f_GLM_full_20260912'
foreach ($item in (Get-ChildItem -LiteralPath $oldCombined -File)) {
 if ($item.Name -match '^Fig[0-9].*\.(png|pdf|svg)$' -or $item.Name -in @('article_metrics.csv','compound_status_counts.csv','summary_metrics.csv')) { $targets.Add($item.FullName) }
}
$records = @()
foreach ($target in $targets) {
 if (-not $target.StartsWith($outputRoot + [IO.Path]::DirectorySeparatorChar,[StringComparison]::OrdinalIgnoreCase)) { throw "Target outside outputs: $target" }
 if ($target.StartsWith($latestRoot,[StringComparison]::OrdinalIgnoreCase)) { throw 'Latest output cannot be deleted' }
 $item = Get-Item -LiteralPath $target
 $descendants = if ($item.PSIsContainer) { @(Get-ChildItem -LiteralPath $target -Recurse -Force) } else { @($item) }
 if ($item.Attributes -band [IO.FileAttributes]::ReparsePoint) { throw "Reparse target: $target" }
 foreach ($entry in $descendants) {
  if ($entry.Attributes -band [IO.FileAttributes]::ReparsePoint) { throw "Reparse entry: $($entry.FullName)" }
  if (-not $entry.PSIsContainer) { $records += [pscustomobject]@{path=$entry.FullName;bytes=$entry.Length;sha256=(Get-FileHash -LiteralPath $entry.FullName -Algorithm SHA256).Hash} }
 }
}
$manifest = [ordered]@{status='PLANNED';targets=@($targets);files=$records;protected='Raw PDFs, original model predictions, Gold history/adjudication, BioMiner source audits, native CP snapshots, actual prediction links, and user-managed GSPT1/graphical abstract retained.'}
$manifestPath = Join-Path $latestRoot '03_Audit/superseded_cleanup_manifest.json'
$manifest | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath $manifestPath -Encoding utf8
if ($Execute) {
 $validation = Get-Content -LiteralPath (Join-Path $latestRoot 'package_validation.json') -Raw | ConvertFrom-Json
 if ($validation.validation -ne 'PASS' -or $validation.release_status -ne 'READY_EXCLUDING_USER_MANAGED_GSPT1') { throw 'New release not validated; no deletion performed' }
 foreach ($target in $targets) { Remove-Item -LiteralPath $target -Recurse -Force }
 $manifest.status = 'DELETED_SUPERSEDED_DERIVED_OUTPUTS'
 $manifest | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath $manifestPath -Encoding utf8
}
[pscustomobject]@{mode=if($Execute){'EXECUTED'}else{'DRY_RUN'};targets=$targets.Count;files=$records.Count}

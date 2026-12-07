$ErrorActionPreference = 'Continue'
$codex = "$env:APPDATA\npm\codex.cmd"
$ws = 'E:\glioma_pdt_analysis'
$log = Join-Path $ws '04_results\logs\codex_figures_v2.log'
$prompt = Get-Content (Join-Path $ws '05_docs\codex_prompt_figures_v2.txt') -Raw -Encoding UTF8
$out = Join-Path $ws '05_docs\codex_figures_v2_last.md'
$prompt | & $codex exec -C $ws --skip-git-repo-check -s workspace-write --color never -o $out - *> $log
"exit=$LASTEXITCODE" | Out-File -FilePath $log -Append -Encoding UTF8

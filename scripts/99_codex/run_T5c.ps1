$ErrorActionPreference = 'Continue'
$codex = "$env:APPDATA\npm\codex.cmd"
$ws = 'E:\glioma_pdt_analysis'
$log = Join-Path $ws '04_results\logs\codex_stage5.log'
$prompt = Get-Content (Join-Path $ws '05_docs\codex_prompt_stage5.txt') -Raw -Encoding UTF8
$out = Join-Path $ws '05_docs\codex_stage5_last.md'
$prompt | & $codex exec -C $ws --skip-git-repo-check -s workspace-write --color never -o $out - *> $log
"exit=$LASTEXITCODE" | Out-File -FilePath $log -Append -Encoding UTF8

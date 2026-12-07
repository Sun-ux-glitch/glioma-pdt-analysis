$ErrorActionPreference = 'Continue'
$dir = 'E:\glioma_pdt_analysis\01_data\downloads\clinical\tcga_xena'
New-Item -ItemType Directory -Force -Path $dir | Out-Null
$log = 'E:\glioma_pdt_analysis\04_results\logs\tcga_xena_download.log'
$items = @(
    @{ n = 'TCGA.GBM.sampleMap/HiSeqV2.gz'; f = 'TCGA-GBM.HiSeqV2.gz' },
    @{ n = 'TCGA.LGG.sampleMap/HiSeqV2.gz'; f = 'TCGA-LGG.HiSeqV2.gz' },
    @{ n = 'TCGA.GBM.sampleMap/GBM_clinicalMatrix'; f = 'TCGA-GBM.clinicalMatrix.tsv' },
    @{ n = 'TCGA.LGG.sampleMap/LGG_clinicalMatrix'; f = 'TCGA-LGG.clinicalMatrix.tsv' }
)
foreach ($it in $items) {
    $out = Join-Path $dir $it.f
    $url = 'https://tcga.xenahubs.net/download/' + $it.n
    $sw = [Diagnostics.Stopwatch]::StartNew()
    curl.exe -sSL --ssl-no-revoke --proxy http://127.0.0.1:7897 -C - --max-time 1800 -o $out -w "$($it.f) http=%{http_code} size=%{size_download} speed=%{speed_download}" $url 2>&1 | Out-File -FilePath $log -Append -Encoding UTF8
    "$([math]::Round($sw.Elapsed.TotalSeconds,1))s" | Out-File -FilePath $log -Append -Encoding UTF8
}

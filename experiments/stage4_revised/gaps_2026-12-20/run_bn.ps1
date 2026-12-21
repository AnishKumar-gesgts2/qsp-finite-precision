param([string]$Name, [string]$ArgLine, [string]$Threads = '2', [string]$WorkDir = 'C:\Users\notso\Documents\qsp-finite-precision')
# Runs one .venv Python command at BelowNormal priority with capped BLAS threads; appends a record to commands.jsonl.
# Child processes (ProcessPoolExecutor workers) inherit the BelowNormal priority class.
$env:OMP_NUM_THREADS=$Threads; $env:MKL_NUM_THREADS=$Threads; $env:OPENBLAS_NUM_THREADS=$Threads; $env:NUMEXPR_NUM_THREADS=$Threads
$py = 'C:\Users\notso\Documents\qsp-finite-precision\.venv\Scripts\python.exe'
$LogDir = 'C:\Users\notso\Documents\qsp-finite-precision\results\stage4_revised\gaps_2026-12-20\logs'
$out = Join-Path $LogDir "$Name.out.log"; $err = Join-Path $LogDir "$Name.err.log"
$t0 = Get-Date
$p = Start-Process -FilePath $py -ArgumentList $ArgLine -WorkingDirectory $WorkDir -RedirectStandardOutput $out -RedirectStandardError $err -NoNewWindow -PassThru; $null = $p.Handle
try { $p.PriorityClass = 'BelowNormal' } catch {}
$prio = $p.PriorityClass
$p.WaitForExit()
$dt = ((Get-Date) - $t0).TotalSeconds
$rec = [ordered]@{name=$Name; args=$ArgLine; cwd=$WorkDir; blas_threads=$Threads; exit=$p.ExitCode; seconds=[math]::Round($dt,1); priority="$prio"; started=$t0.ToString('s')}
($rec | ConvertTo-Json -Compress) | Out-File -Append -Encoding utf8 (Join-Path $LogDir 'commands.jsonl')
"$Name exit=$($p.ExitCode) seconds=$([math]::Round($dt,1)) priority=$prio"

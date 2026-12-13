# Tests for claude-md-fresh.ps1 (#1911, #3584). Run: powershell -NoProfile -File .claude/hooks/claude-md-fresh.tests.ps1
# Builds a scratch repo whose origin/staging ref holds CLAUDE.md v1 then v2, and checks what the hook prints per checkout.
# Exit code = number of failures.
$ErrorActionPreference = 'Stop'
$hook = Join-Path $PSScriptRoot 'claude-md-fresh.ps1'
$tmp = Join-Path ([IO.Path]::GetTempPath()) ("claude-md-fresh-" + [Guid]::NewGuid().ToString('N').Substring(0, 8))
New-Item -ItemType Directory -Path $tmp | Out-Null
function Invoke-Git { & git -C $tmp -c user.name=t -c user.email=t@t -c core.autocrlf=false @args 2>&1 | Out-Null }
function Run-Hook { ('{"cwd":"' + ($tmp -replace '\\', '\\') + '"}') | & powershell -NoProfile -ExecutionPolicy Bypass -File $hook | Out-String }

Invoke-Git init -q
[IO.File]::WriteAllText((Join-Path $tmp 'CLAUDE.md'), "rule one`nrule two`n")
Invoke-Git add CLAUDE.md
Invoke-Git commit -q -m v1
[IO.File]::WriteAllText((Join-Path $tmp 'CLAUDE.md'), "rule one`nrule two`nrule three`n")
Invoke-Git add CLAUDE.md
Invoke-Git commit -q -m v2
Invoke-Git update-ref refs/remotes/origin/staging HEAD
$fail = 0
function Check([string]$name, [bool]$ok) { if ($ok) { Write-Host "ok   $name" } else { Write-Host "FAIL $name"; $script:fail++ } }

# 1. checkout identical to origin/staging: nothing
$out = Run-Hook
Check 'current checkout prints nothing' ([string]::IsNullOrWhiteSpace($out))

# 2. same content with CRLF line endings: still nothing
[IO.File]::WriteAllText((Join-Path $tmp 'CLAUDE.md'), "rule one`r`nrule two`r`nrule three`r`n")
$out = Run-Hook
Check 'CRLF copy of the same content prints nothing' ([string]::IsNullOrWhiteSpace($out))

# 3. an older staging version: staging's text is printed
Invoke-Git checkout -q HEAD~1 -- CLAUDE.md
$out = Run-Hook
Check 'old version: staging text injected' ($out -match 'rule three' -and $out -match 'OLD version')

# 4. edited on the branch (neither current nor a staging version): one-line note, no file text
[IO.File]::WriteAllText((Join-Path $tmp 'CLAUDE.md'), "my own rule`n")
$out = Run-Hook
Check 'branch edit: one line, no text' ($out -match 'differs from' -and $out -notmatch 'rule three')

$ErrorActionPreference = 'Continue'
# 4b. (#3612) SubagentStart: JSON with additionalContext (the project twin stands down only when the runner is installed)
Invoke-Git checkout -q HEAD~1 -- CLAUDE.md
$env:RAYLIBGAME_HOOK_RUNNER = '1'
$out = ('{"cwd":"' + ($tmp -replace '\\', '\\') + '","hook_event_name":"SubagentStart"}') | & powershell -NoProfile -ExecutionPolicy Bypass -File $hook | Out-String
Remove-Item Env:RAYLIBGAME_HOOK_RUNNER
$ok = $false; try { $j = $out | ConvertFrom-Json; $ok = ($j.hookSpecificOutput.hookEventName -eq 'SubagentStart' -and $j.hookSpecificOutput.additionalContext -match 'rule three') } catch {}
Check 'SubagentStart: additionalContext JSON carries staging text' $ok

# 4c. after a compaction (source=compact): a pointer, not the file text
$out = ('{"cwd":"' + ($tmp -replace '\\', '\\') + '","hook_event_name":"SessionStart","source":"compact"}') | & powershell -NoProfile -ExecutionPolicy Bypass -File $hook | Out-String
Check 'compact: pointer only, no staging text' ($out -match 'git show origin/staging:CLAUDE.md' -and $out -notmatch 'rule three')

# 5. (#3612) fetch first: the local origin/staging is stale, the remote has a newer CLAUDE.md -> the hook fetches it
$bare = Join-Path ([IO.Path]::GetTempPath()) ("cmf-bare-" + [Guid]::NewGuid().ToString('N').Substring(0, 8))
$c1 = "$bare-c1"; $c2 = "$bare-c2"
function G([string]$dir, [string[]]$a) { & git -C $dir -c user.name=t -c user.email=t@t -c core.autocrlf=false @a 2>&1 | Out-Null }
& git init -q --bare $bare 2>&1 | Out-Null
& git clone -q $bare $c1 2>&1 | Out-Null
G $c1 @('checkout', '-q', '-b', 'staging')
[IO.File]::WriteAllText((Join-Path $c1 'CLAUDE.md'), "STALE-A`n")
G $c1 @('add', 'CLAUDE.md'); G $c1 @('commit', '-q', '-m', 'a'); G $c1 @('push', '-q', 'origin', 'staging')
& git clone -q -b staging $bare $c2 2>&1 | Out-Null
[IO.File]::WriteAllText((Join-Path $c2 'CLAUDE.md'), "FETCH-MARKER-B`n")
G $c2 @('add', 'CLAUDE.md'); G $c2 @('commit', '-q', '-m', 'b'); G $c2 @('push', '-q', 'origin', 'staging')
G $c1 @('fetch', '-q', 'origin')
$a = (& git -C $c1 rev-parse HEAD).Trim()
G $c1 @('update-ref', 'refs/remotes/origin/staging', $a) # roll the local ref back to A
$out = ('{"cwd":"' + ($c1 -replace '\\', '\\') + '"}') | & powershell -NoProfile -ExecutionPolicy Bypass -File $hook | Out-String
Check 'fetch-first: newer remote CLAUDE.md is seen' ($out -match 'FETCH-MARKER-B')

# 6. fail open: no remote, within 10 s, exit 0
$t2 = "$bare-t2"; New-Item -ItemType Directory $t2 | Out-Null; & git -C $t2 init -q 2>&1 | Out-Null
$sw = [Diagnostics.Stopwatch]::StartNew()
('{"cwd":"' + ($t2 -replace '\\', '\\') + '"}') | & powershell -NoProfile -ExecutionPolicy Bypass -File $hook | Out-Null
Check 'no origin: exit 0 within 10 s' ($LASTEXITCODE -eq 0 -and $sw.Elapsed.TotalSeconds -lt 10)

# 7. fail open: not a repo
$t3 = "$bare-t3"; New-Item -ItemType Directory $t3 | Out-Null
('{"cwd":"' + ($t3 -replace '\\', '\\') + '"}') | & powershell -NoProfile -ExecutionPolicy Bypass -File $hook | Out-Null
Check 'not a repo: exit 0' ($LASTEXITCODE -eq 0)

foreach ($d in @($bare, $c1, $c2, $t2, $t3)) { Remove-Item -Recurse -Force $d -ErrorAction SilentlyContinue }
Remove-Item -Recurse -Force $tmp -ErrorAction SilentlyContinue
exit $fail

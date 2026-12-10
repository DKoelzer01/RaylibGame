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

Remove-Item -Recurse -Force $tmp -ErrorAction SilentlyContinue
exit $fail

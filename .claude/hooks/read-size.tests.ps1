# Tests for read-size.ps1 (#3584). Run: powershell -NoProfile -File .claude/hooks/read-size.tests.ps1
# Exit code = number of failures.
. (Join-Path $PSScriptRoot 'read-size.ps1')
$tmp = Join-Path ([IO.Path]::GetTempPath()) ("read-size-" + [Guid]::NewGuid().ToString('N').Substring(0, 8))
New-Item -ItemType Directory -Path $tmp | Out-Null
$small = Join-Path $tmp 'small.txt'; $big = Join-Path $tmp 'big.txt'; $edge = Join-Path $tmp 'edge.txt'; $img = Join-Path $tmp 'x.png'
[IO.File]::WriteAllLines($small, (1..100 | ForEach-Object { "line $_" }))
[IO.File]::WriteAllLines($big, (1..1500 | ForEach-Object { "line $_" }))
[IO.File]::WriteAllLines($edge, (1..600 | ForEach-Object { "line $_" }))
[IO.File]::WriteAllLines($img, (1..1500 | ForEach-Object { "x" }))

# want = the line count reported (deny) or '' (allow)
$cases = @(
    @('',     @{ file_path = $small }),
    @('',     @{ file_path = $edge }),
    @('1500', @{ file_path = $big }),
    @('',     @{ file_path = $big; limit = 200 }),
    @('',     @{ file_path = $big; offset = 1; limit = 200 }),
    @('',     @{ file_path = $big; offset = 1000 }),
    @('1500', @{ file_path = $big; offset = 100 }),
    @('',     @{ file_path = $img }),
    @('',     @{ file_path = (Join-Path $tmp 'missing.txt') }),
    @('',     @{ file_path = '\\DEWEYSERVER\files\big.txt' }),
    @('',     @{ })
)
$fail = 0
foreach ($k in $cases) {
    $want, $arg = $k
    $got = [string](Get-ReadOverflow ([pscustomobject]$arg))
    if ($got -ne $want) { $fail++; Write-Output "FAIL want '$want' got '$got': $(($arg.GetEnumerator() | ForEach-Object { "$($_.Key)=$($_.Value)" }) -join ' ')" }
}

# the hook itself: deny JSON for a big file, nothing for a small one
function Run-Hook($file) {
    (@{ tool_name = 'Read'; tool_input = @{ file_path = $file } } | ConvertTo-Json -Compress) | & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $PSScriptRoot 'read-size.ps1') | Out-String
}
$o = Run-Hook $big
if ($o -notmatch '"permissionDecision":"deny"' -or $o -notmatch '1500 lines') { $fail++; Write-Output "FAIL hook did not deny a 1500-line Read: $o" }
$o = Run-Hook $small
if (-not [string]::IsNullOrWhiteSpace($o)) { $fail++; Write-Output "FAIL hook printed for a small file: $o" }
Remove-Item -Recurse -Force $tmp -ErrorAction SilentlyContinue
Write-Output "$($cases.Count + 2 - $fail)/$($cases.Count + 2) passed"
exit $fail

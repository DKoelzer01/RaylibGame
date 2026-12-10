# Tests for the SessionStart hooks' decisions (#3525): claude-md-fresh.ps1 (Get-FreshPlan) and lookups-first.ps1
# (Get-LookupsFirstText). Run: powershell -NoProfile -File .claude/hooks/startup-hooks.tests.ps1
# Exit code = number of failures. No CI job runs this: run it by hand and paste the count in the PR.
. (Join-Path $PSScriptRoot 'claude-md-fresh.ps1')
. (Join-Path $PSScriptRoot 'lookups-first.ps1')

$fail = 0
$n = 0
function Check([string]$name, $got, $want) {
    $script:n++
    if ($got -cne $want) { $script:fail++; Write-Output "FAIL $name : want '$want' got '$got'" }
}

# Get-FreshPlan same oldStaging diffChars dirty
Check 'same file prints nothing'                 (Get-FreshPlan $true  $false 0     $false) 'none'
Check 'same wins over the rest'                  (Get-FreshPlan $true  $true  9000  $true)  'none'
Check 'edited on the branch: one line'           (Get-FreshPlan $false $false 0     $false) 'differs'
Check 'edited on a dirty branch: one line'       (Get-FreshPlan $false $false 500   $true)  'differs'
Check 'old, small change: the diff'              (Get-FreshPlan $false $true  800   $false) 'diff'
Check 'old, small change, dirty: the diff'       (Get-FreshPlan $false $true  800   $true)  'diff'
Check 'old, at the limit: the diff'              (Get-FreshPlan $false $true  3000  $false) 'diff'
Check 'old, over the limit, clean: short note'   (Get-FreshPlan $false $true  3001  $false) 'short'
Check 'old, large, clean: short note'            (Get-FreshPlan $false $true  28000 $false) 'short'
Check 'old, large, dirty: the full text'         (Get-FreshPlan $false $true  28000 $true)  'full'
Check 'old, no diff text (git failed), clean'    (Get-FreshPlan $false $true  0     $false) 'short'
Check 'old, no diff text (git failed), dirty'    (Get-FreshPlan $false $true  0     $true)  'full'
Check 'a custom limit'                           (Get-FreshPlan $false $true  800   $false 500) 'short'

# Get-LookupsFirstText: both texts load the tools; only the one without the user-level hook states the rule
$full = Get-LookupsFirstText $false
$short = Get-LookupsFirstText $true
Check 'full text states the rule'        ($full -match 'CODE LOOKUPS FIRST' -and $full -match 'before grep/rg/cat/sed') $true
Check 'short text does not repeat it'    ($short -match 'before grep/rg/cat/sed') $false
Check 'short text points at the rule'    ($short -match 'LOOKUPS REQUIRED') $true
Check 'short text is shorter'            ($short.Length -lt $full.Length) $true
foreach ($t in @($full, $short)) {
    Check 'loads code_find'              ($t -match 'select:mcp__deweyserver__code_find,') $true
    Check 'loads ci_summary'             ($t -match 'mcp__deweyserver__ci_summary"') $true
    Check 'names quiet.sh'               ($t -match 'tools/quiet\.sh') $true
    Check 'names /mcp'                   ($t -match '/mcp reconnects') $true
}

Write-Output "$($n - $fail)/$n passed"
exit $fail

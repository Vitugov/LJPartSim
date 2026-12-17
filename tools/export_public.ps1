# Export a tagged commit of this (working) repository as ONE commit of the public history.
#
# The working repository keeps the full development history and a few private
# folders; the public repository receives snapshots only. A snapshot is the tree of
# the tagged commit minus the private folders, committed on top of the previous
# snapshot. Nothing is copied on disk: the public commit is built from git objects,
# so "public tree == tagged tree without the private folders" holds by construction.
#
# Usage (PowerShell, from anywhere inside the repository):
#   tools\export_public.ps1 -Tag v0.3.0                       # build the snapshot commit locally
#   tools\export_public.ps1 -Tag v0.3.0 -Push -PublicUrl URL  # ...and push it to URL as branch main
#
# The snapshot lives in the local ref refs/public/main. The public URL is passed on
# the command line and is never stored as a remote, so no ordinary "git push" from
# the working repository can reach the public one.
param(
    [Parameter(Mandatory = $true)][string]$Tag,
    [string]$Message = "",
    [string]$PublicUrl = "",
    [switch]$Push,
    [string]$AuthorName = "Max Vitugov",
    [string]$AuthorEmail = "109150605+Vitugov@users.noreply.github.com"
)

# Folders that never leave the working repository.
$PrivateDirs = @("private")
# File names that must not appear anywhere in a snapshot, whatever folder they are in.
$ForbiddenNames = @(
    "product_onepager.md", "roadmap_ea.md", "decision_log.md",
    "first_twenty_minutes.md", "prototype_a_spec.md"
)
$PublicRef = "refs/public/main"

function Fail([string]$text) { Write-Host "export_public: $text" -ForegroundColor Red; exit 1 }
function Run-Git {
    # Runs git, returns stdout lines; stops the script on a non-zero exit code.
    $out = & git @args
    if ($LASTEXITCODE -ne 0) { Fail ("git " + ($args -join " ") + " failed (exit $LASTEXITCODE)") }
    return $out
}

$top = (& git rev-parse --show-toplevel)
if ($LASTEXITCODE -ne 0) { Fail "not inside a git repository" }
Set-Location $top
$gitDir = (Run-Git rev-parse --absolute-git-dir)

$commit = (& git rev-parse --verify --quiet "$Tag^{commit}")
if ($LASTEXITCODE -ne 0 -or -not $commit) { Fail "tag or commit '$Tag' not found" }

# 1. Tree of the tagged commit without the private folders (built in a scratch index).
$scratchIndex = Join-Path $gitDir "export_public.index"
if (Test-Path $scratchIndex) { Remove-Item $scratchIndex -Force }
$env:GIT_INDEX_FILE = $scratchIndex
try {
    Run-Git read-tree $commit | Out-Null
    foreach ($dir in $PrivateDirs) {
        Run-Git rm -r -q --cached --ignore-unmatch -- $dir | Out-Null
    }
    $tree = (Run-Git write-tree)
}
finally {
    Remove-Item Env:\GIT_INDEX_FILE
    if (Test-Path $scratchIndex) { Remove-Item $scratchIndex -Force }
}

# 2. Refuse to publish anything private.
$names = Run-Git ls-tree -r --name-only $tree
foreach ($dir in $PrivateDirs) {
    if ($names | Where-Object { $_ -like "$dir/*" }) { Fail "private folder '$dir' is still in the snapshot" }
}
$leaked = $names | Where-Object { $ForbiddenNames -contains (Split-Path $_ -Leaf) }
if ($leaked) { Fail ("forbidden file(s) in the snapshot: " + ($leaked -join ", ")) }

# Optional tripwires: regular expressions (one per line) kept in .git/export_tripwires.txt,
# which is never tracked. A snapshot whose text matches any of them is refused.
$tripwireFile = Join-Path $gitDir "export_tripwires.txt"
if (Test-Path $tripwireFile) {
    foreach ($pattern in (Get-Content $tripwireFile | Where-Object { $_.Trim() -and -not $_.StartsWith("#") })) {
        $hits = & git grep -I -l -i -E -e $pattern $tree
        if ($LASTEXITCODE -eq 0 -and $hits) {
            $shown = ($hits | Select-Object -First 20 | ForEach-Object { $_ -replace "^[0-9a-f]+:", "" }) -join ", "
            Fail "tripwire /$pattern/ matched in: $shown"
        }
    }
}
else {
    Write-Host "export_public: no tripwire file ($tripwireFile) - text checks skipped" -ForegroundColor Yellow
}

# 3. Commit the tree on top of the previous snapshot.
$parent = (& git rev-parse --verify --quiet "$PublicRef^{commit}")
if ($LASTEXITCODE -ne 0) { $parent = "" }
$alreadyBuilt = $false
if ($parent) {
    $parentTree = (Run-Git rev-parse "$parent^{tree}")
    if ($parentTree -eq $tree) { $alreadyBuilt = $true }
}

if ($alreadyBuilt) {
    # The snapshot of this tag exists already (built earlier, possibly not pushed yet).
    $new = $parent
    Write-Host "export_public: $PublicRef already holds this snapshot ($($new.Substring(0, 10))) - nothing to build"
    if (-not $Push) { exit 0 }
}
else {
    if (-not $Message) { $Message = "Snapshot of $Tag" }

    $env:GIT_AUTHOR_NAME = $AuthorName; $env:GIT_AUTHOR_EMAIL = $AuthorEmail
    $env:GIT_COMMITTER_NAME = $AuthorName; $env:GIT_COMMITTER_EMAIL = $AuthorEmail
    try {
        if ($parent) { $new = (Run-Git commit-tree $tree -p $parent -m $Message) }
        else { $new = (Run-Git commit-tree $tree -m $Message) }
    }
    finally {
        Remove-Item Env:\GIT_AUTHOR_NAME, Env:\GIT_AUTHOR_EMAIL, Env:\GIT_COMMITTER_NAME, Env:\GIT_COMMITTER_EMAIL
    }
    Run-Git update-ref $PublicRef $new | Out-Null

    Write-Host "export_public: $Tag ($($commit.Substring(0, 10))) -> $PublicRef = $($new.Substring(0, 10))"
    Write-Host ("  files in the snapshot : " + @($names).Count)
    Write-Host ("  tree                  : " + $tree)
    if ($parent) { Write-Host ("  changes               : " + ((Run-Git diff --shortstat $parent $new) -join "")) }
}

# 4. Push, only when asked and only to the URL given here.
if ($Push) {
    if (-not $PublicUrl) { Fail "-Push needs -PublicUrl" }
    Write-Host "export_public: pushing $PublicRef to $PublicUrl (branch main)"
    & git push $PublicUrl "${PublicRef}:refs/heads/main"
    if ($LASTEXITCODE -ne 0) { Fail "push failed" }
}
else {
    Write-Host "  not pushed (use -Push -PublicUrl <url>)"
}

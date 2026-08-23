param(
    [string]$Version = ""
)

$ErrorActionPreference = "Stop"
$ProjectRoot = Split-Path -Parent $MyInvocation.MyCommand.Path
Push-Location $ProjectRoot
try {
    if (-not $Version) {
        $VersionLine = Select-String -Path "pyproject.toml" -Pattern '^version = "(.+)"$'
        if (-not $VersionLine) {
            throw "Unable to read the release version from pyproject.toml."
        }
        $Version = $VersionLine.Matches[0].Groups[1].Value
    }

    $Executable = Join-Path $ProjectRoot "dist\EcoTally.exe"
    $ExecutableHash = Join-Path $ProjectRoot "dist\EcoTally.exe.sha256"
    if (-not (Test-Path -LiteralPath $Executable -PathType Leaf)) {
        throw "Build dist\EcoTally.exe before packaging the release."
    }
    if (-not (Test-Path -LiteralPath $ExecutableHash -PathType Leaf)) {
        throw "Build dist\EcoTally.exe.sha256 before packaging the release."
    }

    $Stage = Join-Path $ProjectRoot "build\EcoTally-Windows-x64-v$Version"
    $Archive = Join-Path $ProjectRoot "dist\EcoTally-Windows-x64-v$Version.zip"
    $ArchiveHash = "$Archive.sha256"
    foreach ($Target in ($Stage, $Archive, $ArchiveHash)) {
        if (Test-Path -LiteralPath $Target) {
            throw "Packaging target already exists: $Target"
        }
    }

    New-Item -ItemType Directory -Path $Stage | Out-Null
    Copy-Item -LiteralPath $Executable -Destination $Stage
    Copy-Item -LiteralPath $ExecutableHash -Destination $Stage
    Copy-Item -LiteralPath "packaging\00-开始使用.txt" -Destination $Stage
    foreach ($File in (
        "README.md",
        "README.zh-CN.md",
        "METHODOLOGY.md",
        "VALIDATION.md",
        "RELEASE_NOTES.md",
        "ECOSYSTEM_COMPARISON.md",
        "CITATION.cff",
        "LICENSE"
    )) {
        Copy-Item -LiteralPath $File -Destination $Stage
    }
    Copy-Item -LiteralPath "examples" -Destination $Stage -Recurse

    $StagePrefix = [IO.Path]::GetFullPath($Stage).TrimEnd('\') + '\'
    $Checksums = foreach ($File in Get-ChildItem -LiteralPath $Stage -File -Recurse) {
        $FullName = [IO.Path]::GetFullPath($File.FullName)
        if (-not $FullName.StartsWith($StagePrefix, [StringComparison]::OrdinalIgnoreCase)) {
            throw "Release file is outside the staging directory: $FullName"
        }
        $Relative = $FullName.Substring($StagePrefix.Length).Replace('\', '/')
        $Hash = (Get-FileHash -LiteralPath $File.FullName -Algorithm SHA256).Hash.ToLowerInvariant()
        "$Hash  $Relative"
    }
    $Checksums | Sort-Object | Set-Content `
        -LiteralPath (Join-Path $Stage "checksums.sha256") `
        -Encoding utf8

    Compress-Archive -LiteralPath $Stage -DestinationPath $Archive -CompressionLevel Optimal
    $ZipHash = (Get-FileHash -LiteralPath $Archive -Algorithm SHA256).Hash.ToLowerInvariant()
    "$ZipHash  $(Split-Path -Leaf $Archive)" | Set-Content `
        -LiteralPath $ArchiveHash `
        -Encoding ascii

    Write-Host "Packaged: $Archive"
    Write-Host "SHA-256: $ZipHash"
}
finally {
    Pop-Location
}

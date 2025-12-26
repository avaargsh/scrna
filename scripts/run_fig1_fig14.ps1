param(
  [ValidateSet('docker')]
  [string]$Mode = 'docker',

  [switch]$Force,
  [switch]$SkipDownload,
  [switch]$SkipInstall,

  [int]$FromStep = 1,
  [int]$ToStep = 15,

  [string]$Image = 'bioconductor/bioconductor_docker:latest'
)

$ErrorActionPreference = 'Stop'

$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$ProjectRoot = Resolve-Path (Join-Path $ScriptDir '..')

# Ensure cache/log dirs exist on host
$null = New-Item -ItemType Directory -Force -Path (Join-Path $ProjectRoot '.docker_r_libs')
$null = New-Item -ItemType Directory -Force -Path (Join-Path $ProjectRoot 'results')
$null = New-Item -ItemType Directory -Force -Path (Join-Path $ProjectRoot 'results\logs')

Write-Host "ProjectRoot: $ProjectRoot"
Write-Host "Docker Image: $Image"

# Build args for the inner R runner
$rArgs = @('Rscript', 'scripts/run_fig1_fig14.R')
if ($Force) { $rArgs += '--force' }
if ($SkipDownload) { $rArgs += '--skip-download' }
if ($SkipInstall) { $rArgs += '--skip-install' }
$rArgs += "--from=$FromStep"
$rArgs += "--to=$ToStep"

# Docker args
$dockerArgs = @(
  'run', '--rm',
  '-v', "${ProjectRoot}:/work",
  '-w', '/work',
  '-e', 'R_LIBS_USER=/work/.docker_r_libs',
  '-e', 'TZ=UTC',
  $Image
) + $rArgs

Write-Host 'Running:'
Write-Host ('docker ' + ($dockerArgs -join ' '))

& docker @dockerArgs

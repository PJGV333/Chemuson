# Lo que ocupa la compilación de ChemUSON, y cómo liberarlo sin perder los ejecutables finales.
#
#   .\espacio.ps1                       qué hay y cuánto ocupa; no toca nada
#   .\espacio.ps1 intermedios           enseña lo que se borraría: objetos, incremental y pruebas
#   .\espacio.ps1 intermedios -Hacer    lo borra; quedan chemuson-desktop.exe y chemuson-cli.exe
#   .\espacio.ps1 pruebas [-Hacer]      sólo los perfiles de desarrollo (debug y depurar)
#   .\espacio.ps1 todo [-Hacer]         toda la carpeta de compilación, ejecutables incluidos
#
# Es el mismo programa que espacio.sh. Sólo mira la carpeta de compilación de este proyecto.
param(
    [ValidateSet('ver', 'intermedios', 'pruebas', 'todo')] [string]$Orden = 'ver',
    [switch]$Hacer
)
$ErrorActionPreference = 'Stop'
$raiz = (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$carpeta = if ($env:CARGO_TARGET_DIR) { $env:CARGO_TARGET_DIR } else { Join-Path $raiz 'target' }
if (-not (Test-Path -LiteralPath $carpeta)) { Write-Output "No hay nada compilado en $carpeta"; exit 0 }
$carpeta = (Resolve-Path -LiteralPath $carpeta).Path
if ((Get-Item -LiteralPath $carpeta).Attributes -band [IO.FileAttributes]::ReparsePoint) { throw "$carpeta es un enlace; no lo sigo" }
$marca = Join-Path $carpeta 'CACHEDIR.TAG'
$buena = (Test-Path -LiteralPath $marca) -and (Test-Path -LiteralPath (Join-Path $carpeta '.rustc_info.json'))
if (-not $buena -or -not ((Get-Content -LiteralPath $marca -TotalCount 1) -like 'Signature: 8a477f597d28d172789f06886806bc55*')) {
    throw "$carpeta no parece una carpeta de compilación de Cargo"
}
function Get-Mib([string[]]$Rutas) {
    $suma = 0
    foreach ($ruta in $Rutas) {
        $suma += (Get-ChildItem -LiteralPath $ruta -Recurse -File -Force -ErrorAction SilentlyContinue | Measure-Object Length -Sum).Sum
    }
    [math]::Round($suma / 1MB)
}
$perfiles = @(Get-ChildItem -LiteralPath $carpeta -Recurse -Depth 2 -Directory -Force -Filter '.fingerprint' | ForEach-Object { $_.Parent.FullName } | Sort-Object)
if ($Orden -eq 'ver') {
    Write-Output "${carpeta}: $(Get-Mib $carpeta) MiB"
    foreach ($perfil in $perfiles) {
        Write-Output "  ${perfil}: $(Get-Mib $perfil) MiB"
        foreach ($parte in 'deps', 'incremental', 'examples', 'build') {
            $ruta = Join-Path $perfil $parte
            if (Test-Path -LiteralPath $ruta) { Write-Output "    ${parte}: $(Get-Mib $ruta) MiB" }
        }
    }
    exit 0
}
$lista = @()
switch ($Orden) {
    'todo' { $lista = @($carpeta) }
    'pruebas' { $lista = @($perfiles | Where-Object { (Split-Path $_ -Leaf) -in 'debug', 'depurar' }) }
    'intermedios' {
        foreach ($perfil in $perfiles) {
            foreach ($parte in 'deps', 'incremental', 'examples', 'build', '.fingerprint') {
                $ruta = Join-Path $perfil $parte
                if (Test-Path -LiteralPath $ruta) { $lista += $ruta }
            }
        }
    }
}
if ($lista.Count -eq 0) { Write-Output 'No hay nada que borrar'; exit 0 }
$lista | ForEach-Object { Write-Output $_ }
Write-Output "En total: $(Get-Mib $lista) MiB"
if (-not $Hacer) { Write-Output "No he borrado nada. Para hacerlo: .\espacio.ps1 $Orden -Hacer"; exit 0 }
if (Get-Process cargo, rustc -ErrorAction SilentlyContinue) { throw 'Hay una compilación en marcha' }
Remove-Item -LiteralPath $lista -Recurse -Force
Write-Output 'Borrado.'

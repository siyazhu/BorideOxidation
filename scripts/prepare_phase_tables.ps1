param(
    [string]$NonOxidesRoot = "C:\Users\siya_\Downloads\Non-Oxides-20260618T193629Z-3-001\Non-Oxides",
    [string]$OxidesRoot = "C:\Users\siya_\Downloads\Oxides-20260618T200201Z-3-001\Oxides",
    [string]$OutDir = "tables",
    [int]$RkOrder = 3
)

$ErrorActionPreference = "Stop"

function Read-Scalar {
    param([string]$Path)
    $text = (Get-Content -LiteralPath $Path -TotalCount 1).Trim()
    return [double]::Parse($text, [System.Globalization.CultureInfo]::InvariantCulture)
}

function Get-FormulaFromName {
    param([string]$Name)
    $underscore = $Name.LastIndexOf("_")
    if ($underscore -lt 0 -or $underscore -eq $Name.Length - 1) {
        return $null
    }
    return $Name.Substring($underscore + 1)
}

function Parse-Formula {
    param([string]$Formula)
    $counts = [ordered]@{ Cr = 0.0; Hf = 0.0; B = 0.0; O = 0.0 }
    $matches = [regex]::Matches($Formula, "([A-Z][a-z]?)([0-9.]*)")
    foreach ($match in $matches) {
        $element = $match.Groups[1].Value
        $rawCount = $match.Groups[2].Value
        $count = 1.0
        if ($rawCount -ne "") {
            $count = [double]::Parse($rawCount, [System.Globalization.CultureInfo]::InvariantCulture)
        }
        if ($counts.Contains($element)) {
            $counts[$element] += $count
        }
    }
    return $counts
}

function Export-SortedCsv {
    param(
        [object[]]$Rows,
        [string]$Path
    )
    $Rows | Export-Csv -LiteralPath $Path -NoTypeInformation
}

function Solve-LinearSystem {
    param(
        [object[]]$InputMatrix,
        [double[]]$InputVector
    )

    $n = $InputVector.Count
    $a = @()
    for ($i = 0; $i -lt $n; $i++) {
        $row = @()
        for ($j = 0; $j -lt $n; $j++) {
            $row += [double]$InputMatrix[$i][$j]
        }
        $a += ,$row
    }
    $b = @()
    for ($i = 0; $i -lt $n; $i++) {
        $b += [double]$InputVector[$i]
    }

    for ($col = 0; $col -lt $n; $col++) {
        $pivot = $col
        $pivotAbs = [math]::Abs($a[$pivot][$col])
        for ($row = $col + 1; $row -lt $n; $row++) {
            $candidate = [math]::Abs($a[$row][$col])
            if ($candidate -gt $pivotAbs) {
                $pivot = $row
                $pivotAbs = $candidate
            }
        }
        if ($pivotAbs -lt 1e-14) {
            throw "Singular normal-equation matrix while fitting RK coefficients."
        }
        if ($pivot -ne $col) {
            $tmp = $a[$col]
            $a[$col] = $a[$pivot]
            $a[$pivot] = $tmp
            $tmpB = $b[$col]
            $b[$col] = $b[$pivot]
            $b[$pivot] = $tmpB
        }

        for ($row = $col + 1; $row -lt $n; $row++) {
            $factor = $a[$row][$col] / $a[$col][$col]
            for ($j = $col; $j -lt $n; $j++) {
                $a[$row][$j] -= $factor * $a[$col][$j]
            }
            $b[$row] -= $factor * $b[$col]
        }
    }

    $x = New-Object double[] $n
    for ($i = $n - 1; $i -ge 0; $i--) {
        $sum = $b[$i]
        for ($j = $i + 1; $j -lt $n; $j++) {
            $sum -= $a[$i][$j] * $x[$j]
        }
        $x[$i] = $sum / $a[$i][$i]
    }
    return $x
}

function Fit-Rk {
    param(
        [object[]]$Points,
        [int]$Order
    )

    $hHf = ($Points | Where-Object { [math]::Abs($_.y_Cr_metal_site - 0.0) -lt 1e-10 } | Select-Object -First 1).energy_eV_per_formula
    $hCr = ($Points | Where-Object { [math]::Abs($_.y_Cr_metal_site - 1.0) -lt 1e-10 } | Select-Object -First 1).energy_eV_per_formula
    if ($null -eq $hHf -or $null -eq $hCr) {
        throw "Need both y=0 HfB2 and y=1 CrB2 endpoints for RK fitting."
    }

    $rows = @()
    foreach ($point in $Points) {
        $y = [double]$point.y_Cr_metal_site
        if ($y -le 1e-10 -or $y -ge 1.0 - 1e-10) {
            continue
        }
        $basis = @()
        $prefactor = $y * (1.0 - $y)
        for ($k = 0; $k -le $Order; $k++) {
            $basis += $prefactor * [math]::Pow(2.0 * $y - 1.0, $k)
        }
        $linear = (1.0 - $y) * $hHf + $y * $hCr
        $rows += [pscustomobject]@{
            basis = $basis
            excess = [double]$point.energy_eV_per_formula - $linear
        }
    }

    if ($rows.Count -lt $Order + 1) {
        throw "Not enough interior composition points for RK order $Order."
    }

    $n = $Order + 1
    $normal = @()
    $rhs = New-Object double[] $n
    for ($i = 0; $i -lt $n; $i++) {
        $normalRow = New-Object double[] $n
        for ($j = 0; $j -lt $n; $j++) {
            $value = 0.0
            foreach ($row in $rows) {
                $value += [double]$row.basis[$i] * [double]$row.basis[$j]
            }
            $normalRow[$j] = $value
        }
        $normal += ,$normalRow

        $rhsValue = 0.0
        foreach ($row in $rows) {
            $rhsValue += [double]$row.basis[$i] * [double]$row.excess
        }
        $rhs[$i] = $rhsValue
    }

    $coeffs = Solve-LinearSystem -InputMatrix $normal -InputVector $rhs
    return [pscustomobject]@{
        h_HfB2_eV_per_formula = [double]$hHf
        h_CrB2_eV_per_formula = [double]$hCr
        coefficients = $coeffs
    }
}

function Get-RkEnergy {
    param(
        [double]$Y,
        [double]$HHf,
        [double]$HCr,
        [double[]]$Coefficients
    )

    $h = (1.0 - $Y) * $HHf + $Y * $HCr
    $excess = 0.0
    for ($k = 0; $k -lt $Coefficients.Count; $k++) {
        $excess += $Coefficients[$k] * [math]::Pow(2.0 * $Y - 1.0, $k)
    }
    $h += $Y * (1.0 - $Y) * $excess
    return $h
}

New-Item -ItemType Directory -Force -Path $OutDir | Out-Null

$borideFitPath = Join-Path $NonOxidesRoot "Cr-Hf-B\HEDB1_2\fit_energy.out"
$borideRows = @()
foreach ($line in Get-Content -LiteralPath $borideFitPath) {
    if ($line.Trim() -eq "") {
        continue
    }
    $tokens = $line -split "\s+"
    if ($tokens.Count -lt 7) {
        continue
    }
    $phaseId = $tokens[-1]
    $match = [regex]::Match($phaseId, "a_Cr=([0-9.]+),a_Hf=([0-9.]+)_b_B=([0-9.]+)")
    if (-not $match.Success) {
        continue
    }
    $cr = [double]::Parse($match.Groups[1].Value, [System.Globalization.CultureInfo]::InvariantCulture)
    $hf = [double]::Parse($match.Groups[2].Value, [System.Globalization.CultureInfo]::InvariantCulture)
    $bSub = [double]::Parse($match.Groups[3].Value, [System.Globalization.CultureInfo]::InvariantCulture)
    $y = $cr / ($cr + $hf)
    # fit_energy.out reports the boride energy normalized to one MB2 formula unit,
    # not to one atom. The corresponding SQS directories call this energy_cell.
    $energyFormula = [double]::Parse($tokens[3], [System.Globalization.CultureInfo]::InvariantCulture)
    $fitEnergyFormula = [double]::Parse($tokens[5], [System.Globalization.CultureInfo]::InvariantCulture)
    $formulaAtoms = 3.0
    $borideRows += [pscustomobject]@{
        phase_id = $phaseId
        y_Cr_metal_site = $y
        Cr_stoich = $y
        Hf_stoich = 1.0 - $y
        B_stoich = 2.0 * $bSub
        energy_eV_per_formula = $energyFormula
        energy_eV_per_atom = $energyFormula / $formulaAtoms
        source_fit_energy_eV_per_formula = $fitEnergyFormula
    }
}
$borideRows = $borideRows | Sort-Object y_Cr_metal_site
Export-SortedCsv -Rows $borideRows -Path (Join-Path $OutDir "crhf_boride_energy_points.csv")

$rk = Fit-Rk -Points $borideRows -Order $RkOrder
$coeffRows = @()
for ($k = 0; $k -lt $rk.coefficients.Count; $k++) {
    $coeffRows += [pscustomobject]@{
        term = "L$k"
        value_eV_per_formula = $rk.coefficients[$k]
        value_eV_per_atom = $rk.coefficients[$k] / 3.0
    }
}
Export-SortedCsv -Rows $coeffRows -Path (Join-Path $OutDir "crhf_boride_rk_coefficients.csv")

$fitRows = @()
foreach ($point in $borideRows) {
    $y = [double]$point.y_Cr_metal_site
    $hFit = Get-RkEnergy -Y $y -HHf $rk.h_HfB2_eV_per_formula -HCr $rk.h_CrB2_eV_per_formula -Coefficients $rk.coefficients
    $fitRows += [pscustomobject]@{
        phase_id = $point.phase_id
        y_Cr_metal_site = $y
        energy_eV_per_formula = $point.energy_eV_per_formula
        rk_fit_eV_per_formula = $hFit
        residual_eV_per_formula = $point.energy_eV_per_formula - $hFit
        energy_eV_per_atom = $point.energy_eV_per_atom
        rk_fit_eV_per_atom = $hFit / 3.0
        residual_eV_per_atom = $point.energy_eV_per_atom - $hFit / 3.0
    }
}
Export-SortedCsv -Rows $fitRows -Path (Join-Path $OutDir "crhf_boride_rk_fit_points.csv")

$gridRows = @()
for ($i = 0; $i -le 100; $i++) {
    $y = $i / 100.0
    $hFit = Get-RkEnergy -Y $y -HHf $rk.h_HfB2_eV_per_formula -HCr $rk.h_CrB2_eV_per_formula -Coefficients $rk.coefficients
    $gridRows += [pscustomobject]@{
        y_Cr_metal_site = $y
        H_0K_eV_per_formula = $hFit
        H_0K_eV_per_atom = $hFit / 3.0
    }
}
Export-SortedCsv -Rows $gridRows -Path (Join-Path $OutDir "crhf_boride_rk_grid_0K.csv")

$phaseRows = @()
foreach ($element in @("Cr", "Hf", "B")) {
    $elementDir = Join-Path $NonOxidesRoot $element
    if (-not (Test-Path -LiteralPath $elementDir)) {
        continue
    }
    foreach ($dir in Get-ChildItem -LiteralPath $elementDir -Directory) {
        $energyPath = Join-Path $dir.FullName "energy_per_atom"
        if (-not (Test-Path -LiteralPath $energyPath)) {
            continue
        }
        $formula = Get-FormulaFromName -Name $dir.Name
        if ($null -eq $formula) {
            continue
        }
        $counts = Parse-Formula -Formula $formula
        $phaseRows += [pscustomobject]@{
            phase_id = $dir.Name
            Cr = $counts["Cr"]
            Hf = $counts["Hf"]
            B = $counts["B"]
            O = $counts["O"]
            energy_eV_per_atom = Read-Scalar -Path $energyPath
        }
    }
}

foreach ($dir in Get-ChildItem -LiteralPath $OxidesRoot -Directory -Recurse) {
    $energyPath = Join-Path $dir.FullName "energy_per_atom"
    if (-not (Test-Path -LiteralPath $energyPath)) {
        continue
    }
    $formula = Get-FormulaFromName -Name $dir.Name
    if ($null -eq $formula) {
        continue
    }
    $counts = Parse-Formula -Formula $formula
    if ($counts["O"] -le 0) {
        continue
    }
    $phaseRows += [pscustomobject]@{
        phase_id = $dir.Name
        Cr = $counts["Cr"]
        Hf = $counts["Hf"]
        B = $counts["B"]
        O = $counts["O"]
        energy_eV_per_atom = Read-Scalar -Path $energyPath
    }
}

$phaseRows = $phaseRows | Sort-Object phase_id
Export-SortedCsv -Rows $phaseRows -Path (Join-Path $OutDir "element_and_oxide_phase_table.csv")

$formulaText = @"
y = Cr / (Cr + Hf) on the metal sublattice of Cr_y Hf_(1-y) B2

Units:
  H_b, G_b, and RK coefficients below are eV per Cr/Hf B2 formula unit.
  energy_eV_per_atom columns are average eV per atom from the calculation output.

RK model:
  H_b(y) = (1-y) H_HfB2 + y H_CrB2
           + y(1-y) * Sum_k L_k * (2y-1)^k

Endpoints:
  H_HfB2 = $($rk.h_HfB2_eV_per_formula)
  H_CrB2 = $($rk.h_CrB2_eV_per_formula)

Configurational entropy model:
  G_b(y,T) = H_b(y) + k_B T [ y ln(y) + (1-y) ln(1-y) ]

Use k_B = 8.617333262145e-5 eV/K. The entropy term is zero at y=0 and y=1 by limit.
"@
Set-Content -LiteralPath (Join-Path $OutDir "crhf_boride_g_model.txt") -Value $formulaText

Write-Host "Wrote:"
Write-Host "  $(Join-Path $OutDir "crhf_boride_energy_points.csv")"
Write-Host "  $(Join-Path $OutDir "crhf_boride_rk_coefficients.csv")"
Write-Host "  $(Join-Path $OutDir "crhf_boride_rk_fit_points.csv")"
Write-Host "  $(Join-Path $OutDir "crhf_boride_rk_grid_0K.csv")"
Write-Host "  $(Join-Path $OutDir "crhf_boride_g_model.txt")"
Write-Host "  $(Join-Path $OutDir "element_and_oxide_phase_table.csv")"

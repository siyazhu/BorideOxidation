param(
    [string]$Root = "C:\Users\siya_\Downloads\HfZrB\HfZrB",
    [string]$OutDir = "tables",
    [int]$RkOrder = 3
)

$ErrorActionPreference = "Stop"

function Read-Scalar {
    param([string]$Path)
    $text = (Get-Content -LiteralPath $Path -TotalCount 1).Trim()
    return [double]::Parse($text, [System.Globalization.CultureInfo]::InvariantCulture)
}

function Read-Contcar-Counts {
    param([string]$Path)

    $lines = Get-Content -LiteralPath $Path -TotalCount 8
    if ($lines.Count -lt 7) {
        throw "CONTCAR is too short: $Path"
    }

    $elements = @($lines[5] -split "\s+" | Where-Object { $_ -ne "" } | ForEach-Object { $_.Trim() })
    $countsRaw = @($lines[6] -split "\s+" | Where-Object { $_ -ne "" } | ForEach-Object { $_.Trim() })
    if ($elements.Count -ne $countsRaw.Count) {
        throw "Element/count line mismatch in $Path"
    }

    $counts = [ordered]@{ Hf = 0; Zr = 0; B = 0; O = 0 }
    for ($i = 0; $i -lt $elements.Count; $i++) {
        $element = $elements[$i]
        $count = [int][double]::Parse($countsRaw[$i], [System.Globalization.CultureInfo]::InvariantCulture)
        if ($counts.Keys -contains $element) {
            $counts[$element] += $count
        }
    }
    return $counts
}

function Get-Gcd {
    param([int]$A, [int]$B)
    $a = [math]::Abs($A)
    $b = [math]::Abs($B)
    while ($b -ne 0) {
        $t = $b
        $b = $a % $b
        $a = $t
    }
    return $a
}

function Reduce-Counts {
    param([hashtable]$Counts)
    $values = @()
    foreach ($element in @("Hf", "Zr", "B", "O")) {
        if ([int]$Counts[$element] -gt 0) {
            $values += [int]$Counts[$element]
        }
    }
    if ($values.Count -eq 0) {
        return $Counts
    }

    $gcd = $values[0]
    if ($values.Count -gt 1) {
        foreach ($value in $values[1..($values.Count - 1)]) {
            $gcd = Get-Gcd -A $gcd -B $value
        }
    }
    if ($gcd -le 1) {
        return $Counts
    }

    $reduced = [ordered]@{ Hf = 0; Zr = 0; B = 0; O = 0 }
    foreach ($element in @("Hf", "Zr", "B", "O")) {
        $reduced[$element] = [int]$Counts[$element] / $gcd
    }
    return $reduced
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

    $hZr = ($Points | Where-Object { [math]::Abs($_.y_Hf_metal_site - 0.0) -lt 1e-10 } | Select-Object -First 1).energy_eV_per_formula
    $hHf = ($Points | Where-Object { [math]::Abs($_.y_Hf_metal_site - 1.0) -lt 1e-10 } | Select-Object -First 1).energy_eV_per_formula
    if ($null -eq $hZr -or $null -eq $hHf) {
        throw "Need both y=0 ZrB2 and y=1 HfB2 endpoints for RK fitting."
    }

    $rows = @()
    foreach ($point in $Points) {
        $y = [double]$point.y_Hf_metal_site
        if ($y -le 1e-10 -or $y -ge 1.0 - 1e-10) {
            continue
        }
        $basis = @()
        $prefactor = $y * (1.0 - $y)
        for ($k = 0; $k -le $Order; $k++) {
            $basis += $prefactor * [math]::Pow(2.0 * $y - 1.0, $k)
        }
        $linear = (1.0 - $y) * $hZr + $y * $hHf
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
        h_ZrB2_eV_per_formula = [double]$hZr
        h_HfB2_eV_per_formula = [double]$hHf
        coefficients = $coeffs
    }
}

function Get-RkEnergy {
    param(
        [double]$Y,
        [double]$HZr,
        [double]$HHf,
        [double[]]$Coefficients
    )

    $h = (1.0 - $Y) * $HZr + $Y * $HHf
    $excess = 0.0
    for ($k = 0; $k -lt $Coefficients.Count; $k++) {
        $excess += $Coefficients[$k] * [math]::Pow(2.0 * $Y - 1.0, $k)
    }
    $h += $Y * (1.0 - $Y) * $excess
    return $h
}

New-Item -ItemType Directory -Force -Path $OutDir | Out-Null

$bladeRoot = Join-Path $Root "blade"
$graceRoot = Join-Path $Root "grace"

$borideRows = @()
foreach ($dir in Get-ChildItem -LiteralPath $bladeRoot -Directory) {
    $energyPath = Join-Path $dir.FullName "energy"
    $contcarPath = Join-Path $dir.FullName "CONTCAR"
    if (-not (Test-Path -LiteralPath $energyPath) -or -not (Test-Path -LiteralPath $contcarPath)) {
        continue
    }

    $match = [regex]::Match($dir.Name, "a_Hf=([0-9.]+),a_Zr=([0-9.]+),b_B=([0-9.]+)")
    if (-not $match.Success) {
        continue
    }
    $hf = [double]::Parse($match.Groups[1].Value, [System.Globalization.CultureInfo]::InvariantCulture)
    $zr = [double]::Parse($match.Groups[2].Value, [System.Globalization.CultureInfo]::InvariantCulture)
    $bSub = [double]::Parse($match.Groups[3].Value, [System.Globalization.CultureInfo]::InvariantCulture)
    $y = $hf / ($hf + $zr)

    $counts = Read-Contcar-Counts -Path $contcarPath
    $totalAtoms = [double]($counts["Hf"] + $counts["Zr"] + $counts["B"] + $counts["O"])
    $formulaUnits = [double]($counts["Hf"] + $counts["Zr"])
    if ($formulaUnits -le 0.0) {
        throw "Could not infer MB2 formula units from $contcarPath"
    }
    $energyTotal = Read-Scalar -Path $energyPath

    $borideRows += [pscustomobject]@{
        phase_id = $dir.Name
        y_Hf_metal_site = $y
        Hf_stoich = $y
        Zr_stoich = 1.0 - $y
        B_stoich = 2.0 * $bSub
        energy_eV_per_formula = $energyTotal / $formulaUnits
        energy_eV_per_atom = $energyTotal / $totalAtoms
        source_total_energy_eV = $energyTotal
        source_total_atoms = [int]$totalAtoms
        source_formula_units = [int]$formulaUnits
    }
}
$borideRows = $borideRows | Sort-Object y_Hf_metal_site
$borideRows | Export-Csv -LiteralPath (Join-Path $OutDir "hfzrb_boride_energy_points.csv") -NoTypeInformation

$rk = Fit-Rk -Points $borideRows -Order $RkOrder
$coeffRows = @()
for ($k = 0; $k -lt $rk.coefficients.Count; $k++) {
    $coeffRows += [pscustomobject]@{
        term = "L$k"
        value_eV_per_formula = $rk.coefficients[$k]
        value_eV_per_atom = $rk.coefficients[$k] / 3.0
    }
}
$coeffRows | Export-Csv -LiteralPath (Join-Path $OutDir "hfzrb_boride_rk_coefficients.csv") -NoTypeInformation

$fitRows = @()
foreach ($point in $borideRows) {
    $y = [double]$point.y_Hf_metal_site
    $hFit = Get-RkEnergy -Y $y -HZr $rk.h_ZrB2_eV_per_formula -HHf $rk.h_HfB2_eV_per_formula -Coefficients $rk.coefficients
    $fitRows += [pscustomobject]@{
        phase_id = $point.phase_id
        y_Hf_metal_site = $y
        energy_eV_per_formula = $point.energy_eV_per_formula
        rk_fit_eV_per_formula = $hFit
        residual_eV_per_formula = $point.energy_eV_per_formula - $hFit
        energy_eV_per_atom = $point.energy_eV_per_atom
        rk_fit_eV_per_atom = $hFit / 3.0
        residual_eV_per_atom = $point.energy_eV_per_atom - $hFit / 3.0
    }
}
$fitRows | Export-Csv -LiteralPath (Join-Path $OutDir "hfzrb_boride_rk_fit_points.csv") -NoTypeInformation

$gridRows = @()
for ($i = 0; $i -le 100; $i++) {
    $y = $i / 100.0
    $hFit = Get-RkEnergy -Y $y -HZr $rk.h_ZrB2_eV_per_formula -HHf $rk.h_HfB2_eV_per_formula -Coefficients $rk.coefficients
    $gridRows += [pscustomobject]@{
        y_Hf_metal_site = $y
        H_0K_eV_per_formula = $hFit
        H_0K_eV_per_atom = $hFit / 3.0
    }
}
$gridRows | Export-Csv -LiteralPath (Join-Path $OutDir "hfzrb_boride_rk_grid_0K.csv") -NoTypeInformation

$phaseRows = @()
foreach ($dir in Get-ChildItem -LiteralPath $graceRoot -Directory) {
    $energyPath = Join-Path $dir.FullName "energy"
    $contcarPath = Join-Path $dir.FullName "CONTCAR"
    if (-not (Test-Path -LiteralPath $energyPath) -or -not (Test-Path -LiteralPath $contcarPath)) {
        continue
    }

    $counts = Read-Contcar-Counts -Path $contcarPath
    $totalAtoms = [double]($counts["Hf"] + $counts["Zr"] + $counts["B"] + $counts["O"])
    if ($totalAtoms -le 0.0) {
        continue
    }
    if (($counts["Hf"] + $counts["Zr"] + $counts["B"]) -le 0) {
        continue
    }

    $reduced = Reduce-Counts -Counts $counts
    $energyTotal = Read-Scalar -Path $energyPath
    $phaseRows += [pscustomobject]@{
        phase_id = $dir.Name
        Hf = $reduced["Hf"]
        Zr = $reduced["Zr"]
        B = $reduced["B"]
        O = $reduced["O"]
        energy_eV_per_atom = $energyTotal / $totalAtoms
    }
}
$phaseRows = $phaseRows | Sort-Object phase_id
$phaseRows | Export-Csv -LiteralPath (Join-Path $OutDir "hfzrb_phase_table.csv") -NoTypeInformation

$formulaText = @"
y = Hf / (Hf + Zr) on the metal sublattice of Hf_y Zr_(1-y) B2

Units:
  H_b, G_b, and RK coefficients below are eV per Hf/Zr B2 formula unit.
  energy_eV_per_atom columns are average eV per atom from total cell energy / total atom count.

RK model:
  H_b(y) = (1-y) H_ZrB2 + y H_HfB2
           + y(1-y) * Sum_k L_k * (2y-1)^k

Endpoints:
  H_ZrB2 = $($rk.h_ZrB2_eV_per_formula)
  H_HfB2 = $($rk.h_HfB2_eV_per_formula)

Configurational entropy model:
  G_b(y,T) = H_b(y) + k_B T [ y ln(y) + (1-y) ln(1-y) ]

Use k_B = 8.617333262145e-5 eV/K. The entropy term is zero at y=0 and y=1 by limit.
"@
Set-Content -LiteralPath (Join-Path $OutDir "hfzrb_boride_g_model.txt") -Value $formulaText

Write-Host "Wrote:"
Write-Host "  $(Join-Path $OutDir "hfzrb_boride_energy_points.csv")"
Write-Host "  $(Join-Path $OutDir "hfzrb_boride_rk_coefficients.csv")"
Write-Host "  $(Join-Path $OutDir "hfzrb_boride_rk_fit_points.csv")"
Write-Host "  $(Join-Path $OutDir "hfzrb_boride_rk_grid_0K.csv")"
Write-Host "  $(Join-Path $OutDir "hfzrb_boride_g_model.txt")"
Write-Host "  $(Join-Path $OutDir "hfzrb_phase_table.csv")"

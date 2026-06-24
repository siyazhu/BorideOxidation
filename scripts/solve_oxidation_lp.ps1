param(
    [Parameter(Mandatory = $true)]
    [double]$X,

    [Parameter(Mandatory = $true)]
    [Alias("T")]
    [double]$Temperature,

    [Parameter(Mandatory = $true)]
    [Alias("mu_O")]
    [double]$MuO,

    [string]$PhaseTable = "tables\element_and_oxide_phase_table.csv",
    [string]$BoridePoints = "tables\crhf_boride_energy_points.csv",
    [string]$RkCoefficients = "tables\crhf_boride_rk_coefficients.csv",
    [string]$M1 = "Cr",
    [string]$M2 = "Hf",
    [string]$YColumn = "y_Cr_metal_site",
    [string]$BorideLabel = "",
    [double]$YStep = 0.01,
    [int]$Top = 1,
    [string]$OutputCsv = ""
)

$ErrorActionPreference = "Stop"

if ($X -lt -1e-12 -or $X -gt 1.0 + 1e-12) {
    throw "X must be between 0 and 1."
}
if ($Temperature -lt 0.0) {
    throw "Temperature must be non-negative."
}
if ($YStep -le 0.0 -or $YStep -gt 1.0) {
    throw "YStep must be in (0, 1]."
}
if ($BorideLabel -eq "") {
    $BorideLabel = "${M1}${M2}B2"
}

$kB = 8.617333262145e-5
$residualTol = 1e-7
$amountTol = 1e-9

function To-Double {
    param($Value)
    return [double]::Parse([string]$Value, [System.Globalization.CultureInfo]::InvariantCulture)
}

function Add-Phase {
    param(
        [System.Collections.Generic.List[object]]$List,
        [string]$PhaseId,
        [string]$Kind,
        [double]$M1Amount,
        [double]$M2Amount,
        [double]$B,
        [double]$O,
        [double]$Y,
        [double]$EnergyFormula,
        [double]$GrandFormula
    )

    $List.Add([pscustomobject]@{
        phase_id = $PhaseId
        kind = $Kind
        M1 = $M1Amount
        M2 = $M2Amount
        B = $B
        O = $O
        y = $Y
        energy_formula = $EnergyFormula
        grand_formula = $GrandFormula
    }) | Out-Null
}

function Get-Rk-Enthalpy {
    param(
        [double]$Y,
        [double]$HHf,
        [double]$HCr,
        [double[]]$Coeffs
    )

    $z = 2.0 * $Y - 1.0
    $zPower = 1.0
    $poly = 0.0
    foreach ($coeff in $Coeffs) {
        $poly += $coeff * $zPower
        $zPower *= $z
    }
    return (1.0 - $Y) * $HHf + $Y * $HCr + $Y * (1.0 - $Y) * $poly
}

function Get-Mixing-Term {
    param(
        [double]$Y,
        [double]$T
    )

    if ($Y -le 0.0 -or $Y -ge 1.0 -or $T -eq 0.0) {
        return 0.0
    }
    return $kB * $T * ($Y * [math]::Log($Y) + (1.0 - $Y) * [math]::Log(1.0 - $Y))
}

function Consider-Candidate {
    param(
        [int[]]$Idx,
        [double[]]$Amounts
    )

    for ($ii = 0; $ii -lt $Amounts.Count; $ii++) {
        if ($Amounts[$ii] -lt -$amountTol) {
            return
        }
        if ([math]::Abs($Amounts[$ii]) -lt $amountTol) {
            $Amounts[$ii] = 0.0
        }
    }

    $sumCr = 0.0
    $sumHf = 0.0
    $sumB = 0.0
    $objective = 0.0
    for ($ii = 0; $ii -lt $Idx.Count; $ii++) {
        $phase = $script:phases[$Idx[$ii]]
        $amount = $Amounts[$ii]
        $sumCr += $amount * $phase.Cr
        $sumHf += $amount * $phase.Hf
        $sumB += $amount * $phase.B
        $objective += $amount * $phase.grand_formula
    }

    if ([math]::Abs($sumCr - $script:targetCr) -gt $residualTol) { return }
    if ([math]::Abs($sumHf - $script:targetHf) -gt $residualTol) { return }
    if ([math]::Abs($sumB - $script:targetB) -gt $residualTol) { return }

    if ($objective -lt $script:bestObjective) {
        $script:bestObjective = $objective
        $script:bestIdx = @($Idx)
        $script:bestAmounts = @($Amounts)
    }

    if ($Top -gt 0) {
        $script:topSolutions.Add([pscustomobject]@{
            objective = $objective
            idx = @($Idx)
            amounts = @($Amounts)
        }) | Out-Null

        if ($script:topSolutions.Count -gt [math]::Max(50, $Top * 20)) {
            $script:topSolutions = [System.Collections.Generic.List[object]](
                $script:topSolutions |
                    Sort-Object objective |
                    Select-Object -First ([math]::Max(25, $Top * 10))
            )
        }
    }
}

$fixedByComposition = @{}
foreach ($row in Import-Csv -LiteralPath $PhaseTable) {
    foreach ($requiredColumn in @($M1, $M2, "B", "O", "energy_eV_per_atom")) {
        if (($row.PSObject.Properties.Name -notcontains $requiredColumn)) {
            throw "Missing required column '$requiredColumn' in $PhaseTable."
        }
    }

    $m1Amount = To-Double $row.PSObject.Properties[$M1].Value
    $m2Amount = To-Double $row.PSObject.Properties[$M2].Value
    $b = To-Double $row.B
    $o = To-Double $row.O
    $atoms = $m1Amount + $m2Amount + $b + $o
    if ($atoms -le 0.0) {
        continue
    }

    $energyFormula = (To-Double $row.energy_eV_per_atom) * $atoms
    $grandFormula = $energyFormula - $o * $MuO
    $key = "{0:g12}|{1:g12}|{2:g12}|{3:g12}" -f $m1Amount, $m2Amount, $b, $o

    if (-not $fixedByComposition.ContainsKey($key) -or $grandFormula -lt $fixedByComposition[$key].grand_formula) {
        $fixedByComposition[$key] = [pscustomobject]@{
            phase_id = $row.phase_id
            kind = "fixed"
            M1 = $m1Amount
            M2 = $m2Amount
            B = $b
            O = $o
            y = [double]::NaN
            energy_formula = $energyFormula
            grand_formula = $grandFormula
        }
    }
}

$phaseList = [System.Collections.Generic.List[object]]::new()
foreach ($phase in $fixedByComposition.Values) {
    $phaseList.Add($phase) | Out-Null
}

$borideRows = Import-Csv -LiteralPath $BoridePoints
$hHf = $null
$hCr = $null
foreach ($row in $borideRows) {
    if (($row.PSObject.Properties.Name -notcontains $YColumn)) {
        throw "Missing required column '$YColumn' in $BoridePoints."
    }
    $y = To-Double $row.PSObject.Properties[$YColumn].Value
    $h = To-Double $row.energy_eV_per_formula
    if ([math]::Abs($y) -lt 1e-10) {
        $hHf = $h
    }
    if ([math]::Abs($y - 1.0) -lt 1e-10) {
        $hCr = $h
    }
}
if ($null -eq $hHf -or $null -eq $hCr) {
    throw "Need y=0 and y=1 endpoints in $BoridePoints."
}

$rkRows = Import-Csv -LiteralPath $RkCoefficients | Sort-Object term
$coeffs = @()
foreach ($row in $rkRows) {
    $coeffs += ,(To-Double $row.value_eV_per_formula)
}

$steps = [math]::Max(1, [int][math]::Round(1.0 / $YStep))
for ($i = 0; $i -le $steps; $i++) {
    $y = $i / [double]$steps
    $h = Get-Rk-Enthalpy -Y $y -HHf $hHf -HCr $hCr -Coeffs $coeffs
    $g = $h + (Get-Mixing-Term -Y $y -T $Temperature)
    Add-Phase -List $phaseList `
        -PhaseId ("{0}_y={1:F4}" -f $BorideLabel, $y) `
        -Kind "boride" `
        -M1Amount $y `
        -M2Amount (1.0 - $y) `
        -B 2.0 `
        -O 0.0 `
        -Y $y `
        -EnergyFormula $g `
        -GrandFormula $g
}

$script:phases = @($phaseList)
$script:targetM1 = $X
$script:targetM2 = 1.0 - $X
$script:targetB = 2.0

if (-not ("OxidationVertexLp" -as [type])) {
    Add-Type -TypeDefinition @'
using System;
using System.Collections.Generic;

public sealed class LpSolution {
    public double objective;
    public int[] idx;
    public double[] amounts;
}

public static class OxidationVertexLp {
    const double ResidualTol = 1e-7;
    const double AmountTol = 1e-9;

    static void TrimTop(List<LpSolution> top, int capacity) {
        if (capacity <= 0 || top.Count <= capacity) return;
        top.Sort((a, b) => a.objective.CompareTo(b.objective));
        top.RemoveRange(capacity, top.Count - capacity);
    }

    static void Consider(
        double[] cr, double[] hf, double[] boron, double[] grand,
        double targetCr, double targetHf, double targetB,
        int[] idx, double[] amounts,
        ref LpSolution best, List<LpSolution> top, int topCapacity
    ) {
        for (int i = 0; i < amounts.Length; i++) {
            if (amounts[i] < -AmountTol) return;
            if (Math.Abs(amounts[i]) < AmountTol) amounts[i] = 0.0;
        }

        double sumCr = 0.0;
        double sumHf = 0.0;
        double sumB = 0.0;
        double objective = 0.0;
        for (int i = 0; i < idx.Length; i++) {
            int p = idx[i];
            double amount = amounts[i];
            sumCr += amount * cr[p];
            sumHf += amount * hf[p];
            sumB += amount * boron[p];
            objective += amount * grand[p];
        }

        if (Math.Abs(sumCr - targetCr) > ResidualTol) return;
        if (Math.Abs(sumHf - targetHf) > ResidualTol) return;
        if (Math.Abs(sumB - targetB) > ResidualTol) return;

        var candidate = new LpSolution {
            objective = objective,
            idx = (int[])idx.Clone(),
            amounts = (double[])amounts.Clone()
        };

        if (best == null || objective < best.objective) {
            best = candidate;
        }

        if (topCapacity > 0) {
            top.Add(candidate);
            if (top.Count > topCapacity * 2) TrimTop(top, topCapacity);
        }
    }

    public static LpSolution[] Solve(
        double[] cr, double[] hf, double[] boron, double[] grand,
        double targetCr, double targetHf, double targetB,
        int topCapacity
    ) {
        int n = cr.Length;
        LpSolution best = null;
        var top = new List<LpSolution>();

        for (int i = 0; i < n; i++) {
            double amount = Double.NaN;
            bool ok = true;
            double[] a = { cr[i], hf[i], boron[i] };
            double[] rhs = { targetCr, targetHf, targetB };
            for (int r = 0; r < 3; r++) {
                if (Math.Abs(a[r]) < 1e-14) {
                    if (Math.Abs(rhs[r]) > ResidualTol) { ok = false; break; }
                } else {
                    double candidate = rhs[r] / a[r];
                    if (Double.IsNaN(amount)) amount = candidate;
                    else if (Math.Abs(amount - candidate) > ResidualTol) { ok = false; break; }
                }
            }
            if (ok && !Double.IsNaN(amount)) {
                Consider(cr, hf, boron, grand, targetCr, targetHf, targetB,
                    new int[] { i }, new double[] { amount }, ref best, top, topCapacity);
            }
        }

        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double[] ci = { cr[i], hf[i], boron[i] };
                double[] cj = { cr[j], hf[j], boron[j] };
                double[] rhs = { targetCr, targetHf, targetB };
                for (int r0 = 0; r0 < 3; r0++) {
                    for (int r1 = r0 + 1; r1 < 3; r1++) {
                        double det = ci[r0] * cj[r1] - cj[r0] * ci[r1];
                        if (Math.Abs(det) < 1e-14) continue;
                        double a0 = (rhs[r0] * cj[r1] - cj[r0] * rhs[r1]) / det;
                        double a1 = (ci[r0] * rhs[r1] - rhs[r0] * ci[r1]) / det;
                        Consider(cr, hf, boron, grand, targetCr, targetHf, targetB,
                            new int[] { i, j }, new double[] { a0, a1 }, ref best, top, topCapacity);
                    }
                }
            }
        }

        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                for (int k = j + 1; k < n; k++) {
                    double a00 = cr[i], a01 = cr[j], a02 = cr[k];
                    double a10 = hf[i], a11 = hf[j], a12 = hf[k];
                    double a20 = boron[i], a21 = boron[j], a22 = boron[k];
                    double det =
                        a00 * (a11 * a22 - a12 * a21) -
                        a01 * (a10 * a22 - a12 * a20) +
                        a02 * (a10 * a21 - a11 * a20);
                    if (Math.Abs(det) < 1e-14) continue;

                    double b0 = targetCr, b1 = targetHf, b2 = targetB;
                    double det0 =
                        b0 * (a11 * a22 - a12 * a21) -
                        a01 * (b1 * a22 - a12 * b2) +
                        a02 * (b1 * a21 - a11 * b2);
                    double det1 =
                        a00 * (b1 * a22 - a12 * b2) -
                        b0 * (a10 * a22 - a12 * a20) +
                        a02 * (a10 * b2 - b1 * a20);
                    double det2 =
                        a00 * (a11 * b2 - b1 * a21) -
                        a01 * (a10 * b2 - b1 * a20) +
                        b0 * (a10 * a21 - a11 * a20);

                    Consider(cr, hf, boron, grand, targetCr, targetHf, targetB,
                        new int[] { i, j, k },
                        new double[] { det0 / det, det1 / det, det2 / det },
                        ref best, top, topCapacity);
                }
            }
        }

        if (best == null) return new LpSolution[0];
        top.Add(best);
        TrimTop(top, Math.Max(1, topCapacity));
        return top.ToArray();
    }
}
'@
}

$m1Array = [double[]]($script:phases | ForEach-Object { [double]$_.M1 })
$m2Array = [double[]]($script:phases | ForEach-Object { [double]$_.M2 })
$bArray = [double[]]($script:phases | ForEach-Object { [double]$_.B })
$grandArray = [double[]]($script:phases | ForEach-Object { [double]$_.grand_formula })
$topCapacity = [math]::Max(50, $Top * 20)
$solutions = [OxidationVertexLp]::Solve(
    $m1Array,
    $m2Array,
    $bArray,
    $grandArray,
    $script:targetM1,
    $script:targetM2,
    $script:targetB,
    $topCapacity
)

if ($solutions.Count -eq 0) {
    throw "No feasible phase assemblage found."
}
$script:topSolutions = @($solutions | Sort-Object objective)
$bestSolution = $script:topSolutions[0]

function Show-Solution {
    param(
        [object]$Solution,
        [int]$Rank
    )

    $totalAmount = 0.0
    $oxygen = 0.0
    $borideAmount = 0.0
    $borideYAmount = 0.0
    for ($ii = 0; $ii -lt $Solution.idx.Count; $ii++) {
        $phase = $script:phases[$Solution.idx[$ii]]
        $amount = [double]$Solution.amounts[$ii]
        if ($amount -le 0.0) { continue }
        $totalAmount += $amount
        $oxygen += $amount * $phase.O
        if ($phase.kind -eq "boride") {
            $borideAmount += $amount
            $borideYAmount += $amount * $phase.y
        }
    }

    Write-Host ""
    Write-Host "Solution #$Rank"
    Write-Host ("  Omega = {0:R} eV per initial formula" -f $Solution.objective)
    Write-Host ("  absorbed_O_atoms = {0:R}" -f $oxygen)
    if ($borideAmount -gt 0.0) {
        Write-Host ("  boride_amount = {0:R}, average_boride_y_{1} = {2:R}" -f $borideAmount, $M1, ($borideYAmount / $borideAmount))
    } else {
        Write-Host "  boride_amount = 0"
    }

    $rows = @()
    for ($ii = 0; $ii -lt $Solution.idx.Count; $ii++) {
        $phase = $script:phases[$Solution.idx[$ii]]
        $amount = [double]$Solution.amounts[$ii]
        if ($amount -le 0.0) { continue }
        $displayRow = [ordered]@{
            phase_id = $phase.phase_id
            kind = $phase.kind
            "y_$M1" = if ($phase.kind -eq "boride") { $phase.y } else { "" }
            amount_formula_units = $amount
            phase_fraction_formula = if ($totalAmount -gt 0.0) { $amount / $totalAmount } else { 0.0 }
            grand_eV_per_formula = $phase.grand_formula
        }
        $rows += [pscustomobject]$displayRow
    }
    $rows | Format-Table -AutoSize | Out-String | Write-Host
}

Write-Host "Input:"
Write-Host ("  x_{0} = {1:R}" -f $M1, $X)
Write-Host ("  T_K = {0:R}" -f $Temperature)
Write-Host ("  mu_O_eV_per_atom = {0:R}" -f $MuO)
Write-Host ("  M1/M2 = {0}/{1}" -f $M1, $M2)
Write-Host ("  fixed_phases_after_polymorph_filter = {0}" -f $fixedByComposition.Count)
Write-Host ("  boride_pseudo_phases = {0}" -f ($steps + 1))

if ($Top -le 1) {
    Show-Solution -Solution $bestSolution -Rank 1
} else {
    $rank = 1
    $seen = @{}
    foreach ($solution in ($script:topSolutions | Sort-Object objective)) {
        $positiveIds = @()
        for ($ii = 0; $ii -lt $solution.idx.Count; $ii++) {
            if ([double]$solution.amounts[$ii] -gt $amountTol) {
                $positiveIds += $script:phases[$solution.idx[$ii]].phase_id
            }
        }
        $key = ($positiveIds | Sort-Object) -join "|"
        if ($seen.ContainsKey($key)) {
            continue
        }
        $seen[$key] = $true
        Show-Solution -Solution $solution -Rank $rank
        $rank++
        if ($rank -gt $Top) {
            break
        }
    }
}

if ($OutputCsv -ne "") {
    $totalAmount = ($bestSolution.amounts | Measure-Object -Sum).Sum
    $outRows = @()
    for ($ii = 0; $ii -lt $bestSolution.idx.Count; $ii++) {
        $phase = $script:phases[$bestSolution.idx[$ii]]
        $amount = [double]$bestSolution.amounts[$ii]
        if ($amount -le 0.0) { continue }
        $outputRow = [ordered]@{
            phase_id = $phase.phase_id
            kind = $phase.kind
            "y_$M1" = if ($phase.kind -eq "boride") { $phase.y } else { "" }
            amount_formula_units = $amount
            phase_fraction_formula = if ($totalAmount -gt 0.0) { $amount / $totalAmount } else { 0.0 }
            ($M1) = $phase.M1
            ($M2) = $phase.M2
            B = $phase.B
            O = $phase.O
            energy_eV_per_formula = $phase.energy_formula
            grand_eV_per_formula = $phase.grand_formula
            objective_contribution_eV = $amount * $phase.grand_formula
        }
        $outRows += [pscustomobject]$outputRow
    }
    $outRows | Export-Csv -LiteralPath $OutputCsv -NoTypeInformation
    Write-Host ""
    Write-Host "Wrote best assemblage CSV: $OutputCsv"
}

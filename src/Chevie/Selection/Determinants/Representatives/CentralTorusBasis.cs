using System.Numerics;
using static Chevie.DeterminantArithmetic;
using static Chevie.TypeAClassPhases;

namespace Chevie;

// IntegerLattice.ts and RationalTorusPoints.ts (MIT, see PROVENANCE.md).
// For U(qM−I)V = D we only need U applied to the attachment b.
// Track V and V^−t simultaneously to retain the original point and weight bases.
internal sealed class CentralTorusBasis
{
    private readonly BigInteger[,] right;
    private readonly BigInteger[,] dual;
    private readonly BigInteger[] attachment;
    private readonly BigInteger[] diagonal;
    internal IReadOnlyList<BigInteger> Moduli { get; }

    internal CentralTorusBasis(TypeAFieldBranch branch, BigInteger q)
    {
        var n = branch.Frobenius.Count;
        var matrix = new BigInteger[n, n];
        right = TypeAPresentation.Identity(n);
        dual = TypeAPresentation.Identity(n);
        attachment = branch.KernelCoordinates.ToArray();
        diagonal = new BigInteger[n];
        Moduli = Array.AsReadOnly(diagonal);
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                matrix[i, j] = q * branch.Frobenius[i][j] - (i == j ? 1 : 0);

        // Match the reference's row-major tie order. A different valid
        // Smith basis could change both marked digits and representative keys.
        for (var k = 0; k < n; k++)
        {
            int row = k, column = k;
            for (var i = k; i < n; i++)
                for (var j = k; j < n; j++)
                    if (!matrix[i, j].IsZero && (matrix[row, column].IsZero ||
                        BigInteger.Abs(matrix[i, j]) < BigInteger.Abs(matrix[row, column])))
                        (row, column) = (i, j);
            SwapRows(k, row);
            SwapColumns(k, column);
            ReducePivot(k);
            if (matrix[k, k].Sign < 0) AddRow(k, k, -2);
            diagonal[k] = matrix[k, k];
        }

        void ReducePivot(int k)
        {
            while (true)
            {
                var i = k + 1;
                while (i < n && matrix[i, k].IsZero) i++;
                if (i < n)
                {
                    AddRow(i, k, -matrix[i, k] / matrix[k, k]);
                    if (!matrix[i, k].IsZero) SwapRows(i, k);
                    continue;
                }
                var j = k + 1;
                while (j < n && matrix[k, j].IsZero) j++;
                if (j < n)
                {
                    var scale = -matrix[k, j] / matrix[k, k];
                    for (i = 0; i < n; i++)
                    {
                        matrix[i, j] += scale * matrix[i, k];
                        right[i, j] += scale * right[i, k];
                        dual[i, k] -= scale * dual[i, j];
                    }
                    if (!matrix[k, j].IsZero) SwapColumns(j, k);
                    continue;
                }
                // An isolated pivot must still divide the entire trailing block.
                var offending = -1;
                for (i = k + 1; i < n && offending < 0; i++)
                    for (j = k + 1; j < n; j++)
                        if (matrix[i, j] % matrix[k, k] != 0) offending = i;
                if (offending < 0) return;
                AddRow(k, offending, 1);
            }
        }

        void SwapRows(int i, int j)
        {
            (attachment[i], attachment[j]) = (attachment[j], attachment[i]);
            for (var k = 0; k < n; k++)
                (matrix[i, k], matrix[j, k]) = (matrix[j, k], matrix[i, k]);
        }

        void SwapColumns(int i, int j)
        {
            for (var k = 0; k < n; k++)
            {
                (matrix[k, i], matrix[k, j]) = (matrix[k, j], matrix[k, i]);
                (right[k, i], right[k, j]) = (right[k, j], right[k, i]);
                (dual[k, i], dual[k, j]) = (dual[k, j], dual[k, i]);
            }
        }

        void AddRow(int i, int j, BigInteger scale)
        {
            attachment[i] += scale * attachment[j];
            for (var k = 0; k < n; k++) matrix[i, k] += scale * matrix[j, k];
        }
    }

    internal Rational[] Point(Rational discrepancy, IReadOnlyList<BigInteger>? digits = null)
    {
        if (digits != null && digits.Count != diagonal.Length)
            throw new ArgumentException("Supply one Smith digit per central direction.", nameof(digits));
        var point = new Rational[diagonal.Length];
        for (var j = 0; j < diagonal.Length; j++)
        {
            var coordinate = (discrepancy * attachment[j] + (digits?[j] ?? 0)) / diagonal[j];
            for (var i = 0; i < point.Length; i++) point[i] += right[i, j] * coordinate;
        }
        return Array.ConvertAll(point, ModuloOne);
    }

    internal BigInteger[] Weight(BigInteger[] digits)
    {
        var weight = new BigInteger[diagonal.Length];
        for (var i = 0; i < weight.Length; i++)
            for (var j = 0; j < weight.Length; j++) weight[i] += dual[i, j] * digits[j];
        return weight;
    }

    // Reduce Vᵗw modulo D. Keep the quotient paired with Ub for the scalar correction.
    internal (BigInteger[] Weight, BigInteger Correction) Normalize(IReadOnlyList<BigInteger> weight)
    {
        if (weight.Count != diagonal.Length)
            throw new ArgumentException("Supply one weight per central direction.", nameof(weight));
        var digits = new BigInteger[diagonal.Length];
        var correction = BigInteger.Zero;
        for (var i = 0; i < diagonal.Length; i++)
        {
            var x = BigInteger.Zero;
            for (var j = 0; j < diagonal.Length; j++) x += right[j, i] * weight[j];
            digits[i] = Mod(x, diagonal[i]);
            correction += (x - digits[i]) / diagonal[i] * attachment[i];
        }
        return (Weight(digits), correction);
    }

    internal IEnumerable<BigInteger[]> Digits()
    {
        var digits = new BigInteger[diagonal.Length];
        while (true)
        {
            yield return digits.ToArray();
            var i = digits.Length - 1;
            while (i >= 0 && ++digits[i] == diagonal[i]) digits[i--] = 0;
            if (i < 0) yield break;
        }
    }
}

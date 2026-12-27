using System.Numerics;

namespace Chevie;

// CentralKernel.ts and RootDatumCoset.ts (MIT, see PROVENANCE.md).
internal sealed class TypeAPresentation
{
    internal TypeAGroup? Group { get; }
    internal TypeAForm Form { get; }
    internal int Dimension { get; }
    internal int KernelOrder { get; }
    internal IReadOnlyList<BigInteger> Coordinates { get; }
    internal IReadOnlyList<IReadOnlyList<int>> Action { get; }
    internal int RequiredPrimePart { get; }
    internal int Step => Form == TypeAForm.Linear ? 1 : -1;

    internal TypeAPresentation(TypeAGroup? group, TypeAForm form, int dimension, int kernelOrder,
        IReadOnlyList<BigInteger>? kernelCoordinates = null, IReadOnlyList<IReadOnlyList<int>>? frobenius = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 1);
        if (!Enum.IsDefined(form)) throw new ArgumentOutOfRangeException(nameof(form));
        if (kernelOrder < 1 || dimension % kernelOrder != 0)
            throw new ArgumentOutOfRangeException(nameof(kernelOrder), "The kernel order must divide the dimension.");
        Group = group;
        Form = form;
        Dimension = dimension;
        KernelOrder = kernelOrder;
        var rank = frobenius?.Count ?? kernelCoordinates?.Count ?? 0;
        if (kernelCoordinates != null && kernelCoordinates.Count != rank)
            throw new ArgumentException("The central vector and matrix must have the same rank.", nameof(kernelCoordinates));
        Coordinates = Array.AsReadOnly(kernelCoordinates?.ToArray() ?? new BigInteger[rank]);
        Action = CopyAction(rank, frobenius);

        // The order of M b − ε b modulo m must be a power of the characteristic.
        var divisor = new BigInteger(kernelOrder);
        for (var i = 0; i < rank; i++)
        {
            var defect = -Step * Coordinates[i];
            for (var j = 0; j < rank; j++) defect += Action[i][j] * Coordinates[j];
            divisor = BigInteger.GreatestCommonDivisor(divisor, defect);
        }
        RequiredPrimePart = kernelOrder / (int)divisor;
    }

    private static IReadOnlyList<IReadOnlyList<int>> CopyAction(int rank, IReadOnlyList<IReadOnlyList<int>>? frobenius)
    {
        var rows = new IReadOnlyList<int>[rank];
        for (var i = 0; i < rank; i++)
        {
            if (frobenius != null && frobenius[i]?.Count != rank)
                throw new ArgumentException("The central action must be square.", nameof(frobenius));
            var row = frobenius?[i].ToArray() ?? new int[rank];
            if (frobenius == null) row[i] = 1;
            rows[i] = Array.AsReadOnly(row);
        }
        if (frobenius != null && !HasFiniteOrder(rows))
            throw new ArgumentException("The central action must have order at most 1024.", nameof(frobenius));
        return Array.AsReadOnly(rows);
    }

    // Central torus order det(qI − M) from integral power traces.
    // The same exact matrix products certify finite order in a sheared basis.
    internal static LaurentPolynomial CentralOrder(IReadOnlyList<IReadOnlyList<int>> matrix)
    {
        var n = matrix.Count;
        var coefficients = new Rational[n + 1];
        coefficients[n] = 1;
        var traces = new BigInteger[n + 1];
        var power = Identity(n);
        for (var k = 1; k <= n; k++)
        {
            power = Multiply(power, matrix);
            for (var i = 0; i < n; i++) traces[k] += power[i, i];
            for (var j = 1; j <= k; j++)
                coefficients[n - k] -= coefficients[n - k + j] * traces[j];
            coefficients[n - k] /= k;
        }
        return new(coefficients);
    }

    internal static BigInteger[,] Identity(int n)
    {
        var matrix = new BigInteger[n, n];
        for (var i = 0; i < n; i++) matrix[i, i] = 1;
        return matrix;
    }

    private static BigInteger[,] Multiply(BigInteger[,] left, IReadOnlyList<IReadOnlyList<int>> right)
    {
        var n = right.Count;
        var product = new BigInteger[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                for (var k = 0; k < n; k++) product[i, j] += left[i, k] * right[k][j];
        return product;
    }

    // A positive power equal to the identity also certifies integral invertibility.
    private static bool HasFiniteOrder(IReadOnlyList<int>[] matrix)
    {
        var n = matrix.Length;
        var power = Identity(n);
        for (var order = 1; order <= 1024; order++)
        {
            power = Multiply(power, matrix);
            var identity = true;
            for (var i = 0; i < n && identity; i++)
                for (var j = 0; j < n; j++)
                    if (power[i, j] != (i == j ? 1 : 0)) identity = false;
            if (identity) return true;
        }
        return false;
    }
}

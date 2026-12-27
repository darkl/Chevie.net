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

    // A positive power equal to the identity also certifies integral invertibility.
    private static bool HasFiniteOrder(IReadOnlyList<int>[] matrix)
    {
        var n = matrix.Length;
        var power = new BigInteger[n, n];
        for (var i = 0; i < n; i++) power[i, i] = 1;
        for (var order = 1; order <= 1024; order++)
        {
            var next = new BigInteger[n, n];
            var identity = true;
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    for (var k = 0; k < n; k++) next[i, j] += power[i, k] * matrix[k][j];
                    if (next[i, j] != (i == j ? 1 : 0)) identity = false;
                }
            if (identity) return true;
            power = next;
        }
        return false;
    }
}

using System.Globalization;
using System.Numerics;
using System.Text.Json;

namespace Chevie;

/// <summary>Named determinant families. Finite projective images and full rational adjoints are separate choices.</summary>
public enum TypeAGroup
{
    /// <summary>Special linear group.</summary>
    SL,
    /// <summary>Special unitary group.</summary>
    SU,
    /// <summary>Projective image of SL.</summary>
    PSL,
    /// <summary>Projective image of SU.</summary>
    PSU,
    /// <summary>Full projective linear group.</summary>
    PGL,
    /// <summary>Full projective unitary group.</summary>
    PGU
}

/// <summary>Frobenius action on the derived type A group.</summary>
public enum TypeAForm
{
    /// <summary>Split action with determinant period q − 1.</summary>
    Linear,
    /// <summary>Unitary action with determinant period q + 1.</summary>
    Unitary
}

/// <summary>An attainable determinant field branch, before choosing any character or class.</summary>
/// <remarks>The field index is gcd(2n, q − ε). The factor of two distinguishes
/// branches that have the same center order but different determinant marks.</remarks>
public sealed class TypeAFieldBranch
{
    /// <summary>Versioned group identifier in the TsChevie selector ordering.</summary>
    public string Id { get; }

    /// <summary>Named group, or null for an explicit central presentation.</summary>
    public TypeAGroup? Group { get; }

    /// <summary>Natural dimension n of the derived family.</summary>
    public int Dimension { get; }

    /// <summary>Linear or unitary Frobenius action.</summary>
    public TypeAForm Form { get; }

    /// <summary>Sign ε, equal to 1 for linear and −1 for unitary.</summary>
    public int Step { get; }

    /// <summary>Modulus 2n of the determinant condition.</summary>
    public long Modulus => 2L * Dimension;

    /// <summary>Required value of gcd(2n, q − ε).</summary>
    public long FieldIndex { get; }

    /// <summary>Required prime characteristic, or null when any odd characteristic is allowed subject to the index.</summary>
    public int? Characteristic { get; }

    /// <summary>Order m of the central kernel. Projective images use the special group's lift.</summary>
    public int KernelOrder { get; }

    /// <summary>Kernel attachment vector in the supplied central basis.</summary>
    public IReadOnlyList<BigInteger> KernelCoordinates { get; }

    /// <summary>Finite-order action on columns of central coordinates. An empty matrix denotes a trivial torus.</summary>
    public IReadOnlyList<IReadOnlyList<int>> Frobenius { get; }

    /// <summary>Part of m that the characteristic must kill for the attachment to be stable.</summary>
    public int RequiredPrimePart { get; }

    /// <summary>Number gcd(m, q − ε) of rational obstruction labels.</summary>
    public int ObstructionCount { get; }

    /// <summary>Order of the rational scalar kernel acting trivially on the central torus.</summary>
    public int ScalarKernel { get; }

    /// <summary>Index gcd(n/m, q − ε) used for determinant marks on the lift.</summary>
    public int DeterminantIndex { get; }

    internal bool IsImage => Group is TypeAGroup.PSL or TypeAGroup.PSU;
    internal int ScalarIndex => (int)BigInteger.GreatestCommonDivisor(Dimension, FieldIndex);

    internal TypeAFieldBranch(TypeAPresentation input, long index, int? characteristic)
    {
        Group = input.Group;
        Form = input.Form;
        Step = input.Step;
        Dimension = input.Dimension;
        KernelOrder = input.KernelOrder;
        KernelCoordinates = input.Coordinates;
        Frobenius = input.Action;
        RequiredPrimePart = input.RequiredPrimePart;
        FieldIndex = index;
        Characteristic = characteristic;
        ObstructionCount = (int)BigInteger.GreatestCommonDivisor(KernelOrder, index);
        ScalarKernel = (int)KernelCoordinates.Aggregate(new BigInteger(ObstructionCount), BigInteger.GreatestCommonDivisor);
        DeterminantIndex = (int)BigInteger.GreatestCommonDivisor(Dimension / KernelOrder, index);
        Id = Identifier();
    }

    /// <summary>Tests the characteristic and exact determinant index at a prime power of arbitrary size.</summary>
    /// <param name="fieldSize">Field size q, including for the unitary form over the field of order q².</param>
    /// <returns>True if this branch contains q. Individual family capacities are separate conditions.</returns>
    /// <exception cref="ArgumentOutOfRangeException">The size is not a prime power of at least two.</exception>
    public bool Admits(BigInteger fieldSize)
    {
        var p = PrimePower.Validate(fieldSize).Characteristic;
        return (Characteristic is int required ? p == required : !p.IsEven)
            && BigInteger.GreatestCommonDivisor(Modulus, fieldSize - Step) == FieldIndex;
    }

    // Field.ts sorts group keys and encodes large attachment coordinates as decimal strings.
    private string Identifier()
    {
        var json = Group is TypeAGroup named
            ? JsonSerializer.Serialize(new { dimension = Dimension, fieldIndex = FieldIndex, kind = named.ToString().ToLowerInvariant() })
            : JsonSerializer.Serialize(new
            {
                dimension = Dimension, fieldIndex = FieldIndex, form = Form.ToString().ToLowerInvariant(),
                frobenius = Frobenius, kernelCoordinates = KernelCoordinates.Select(x => x.ToString(CultureInfo.InvariantCulture)),
                kernelOrder = KernelOrder, kind = "type-a"
            });
        return "ordinary/v1/" + Uri.EscapeDataString(json);
    }
}

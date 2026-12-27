namespace Chevie;

/// <summary>A compressed signed Frobenius orbit with its affine expansion.</summary>
/// <param name="Name">Cyclic start variable kᵢ on rows or jᵢ on classes.</param>
/// <param name="Degree">Period e after compression by the scalar order h.</param>
/// <param name="Partition">Dual partition or Jordan block sizes, in decreasing order.</param>
/// <param name="Residue">Required start modulo h.</param>
/// <param name="Modulus">Cyclic modulus qᵉ − εᵉ of the compressed start.</param>
/// <param name="Copies">Number of distinct orbits in the full lift.</param>
/// <param name="Period">Frobenius period of each lifted orbit.</param>
/// <param name="Rotation">Frobenius shift on returning from the last copy to the first.</param>
/// <param name="Slope">Coefficient of the start in the lifted exponent.</param>
/// <param name="Stride">Additive increment per copy, starting with copy zero.</param>
public sealed record DeterminantSlot(string Name, int Degree, IReadOnlyList<int> Partition, int Residue,
    LaurentPolynomial Modulus, int Copies, int Period, int Rotation, LaurentPolynomial Slope, LaurentPolynomial Stride);

/// <summary>Distinct compressed orbits required in one degree and residue pool.</summary>
/// <param name="Degree">Signed Frobenius period.</param>
/// <param name="Residue">Start modulo the rational scalar stabilizer order.</param>
/// <param name="Required">Slots sharing the pool across all partitions.</param>
/// <param name="Available">Exact polynomial supply before determinant and stabilizer conditions.</param>
public sealed record DeterminantCapacity(int Degree, int Residue, int Required, LaurentPolynomial Available);

/// <summary>A type A family on a fixed determinant field branch.</summary>
public abstract class DeterminantFamily
{
    /// <summary>Identifier scoped to the branch, side, series and ordered mark.</summary>
    public string Id { get; }
    /// <summary>Scalar stabilizer series h in the selector ordering.</summary>
    public string Series { get; }
    /// <summary>Ordered compressed orbit labels and the character or class mark.</summary>
    public string Label { get; }
    /// <summary>Exact order h of the rational scalar stabilizer of the decorated full spectrum.</summary>
    public int ScalarOrder { get; }
    /// <summary>Compressed coordinates in argument order.</summary>
    public IReadOnlyList<DeterminantSlot> Slots { get; }
    /// <summary>Zero-based permutation on expanded Frobenius positions induced by translation by 1/h.</summary>
    public IReadOnlyList<int> Permutation { get; }
    /// <summary>Number of determinant twists or scalar translations to identify.</summary>
    public int TranslationOrder { get; }
    /// <summary>Number of central extensions of the normalized lift.</summary>
    public int ExtensionCount { get; }
    /// <summary>Central weights wᵢ on rows or torus points tᵢ on columns, in the branch basis.</summary>
    public IReadOnlyList<string> CentralVariables { get; }
    /// <summary>Orbit supplies in order of first appearance.</summary>
    public IReadOnlyList<DeterminantCapacity> Capacities { get; }
    /// <summary>Family count on the branch, including exact stabilizer and determinant conditions.</summary>
    public LaurentPolynomial Multiplicity { get; }

    internal IEnumerable<DeterminantSlot> Expanded => Slots.SelectMany(s => Enumerable.Repeat(s, s.Copies));

    internal DeterminantFamily(DeterminantProfile profile, int position, string mark, LaurentPolynomial multiplicity)
    {
        ScalarOrder = profile.Order;
        Series = FormattableString.Invariant($"h={ScalarOrder}");
        Label = profile.Label + mark;
        Id = profile.Prefix + FormattableString.Invariant($"{position}/") +
            Uri.EscapeDataString($"[\"{Series}\",\"{Label}\"]");
        Slots = profile.Slots;
        Permutation = profile.Permutation;
        TranslationOrder = profile.TranslationOrder;
        ExtensionCount = profile.ExtensionCount;
        CentralVariables = profile.CentralVariables;
        Capacities = profile.Capacities;
        Multiplicity = multiplicity;
    }
}

/// <summary>An ordered irreducible constituent family on the dual spectrum.</summary>
public sealed class DeterminantCharacterFamily : DeterminantFamily
{
    /// <summary>Zero-based constituent in Whittaker order.</summary>
    public int Index { get; }
    /// <summary>Number of ordered constituents after restriction.</summary>
    public int Order { get; }
    /// <summary>Step through the scalar stabilizer for the constituent projector.</summary>
    public int Stride => ScalarOrder / Order;
    /// <summary>Common degree of one irreducible in the family.</summary>
    public LaurentPolynomial Degree { get; }

    internal DeterminantCharacterFamily(DeterminantProfile profile, int position, int index, int order,
        LaurentPolynomial multiplicity, LaurentPolynomial degree)
        : base(profile, position, FormattableString.Invariant($" constituent {index}/{order}"), multiplicity)
        => (Index, Order, Degree) = (index, order, degree);
}

/// <summary>A conjugacy class family in a specified obstruction coset and determinant frame.</summary>
public sealed class DeterminantClassFamily : DeterminantFamily
{
    /// <summary>Rational obstruction index. Zero denotes the lifting coset.</summary>
    public int Obstruction { get; }
    /// <summary>Determinant exponent of the normalized lift.</summary>
    public int DeterminantExponent { get; }
    /// <summary>Number of possible marks for the chosen Jordan blocks.</summary>
    public int MarkCount { get; }
    /// <summary>Zero-based determinant mark relative to the fixed cut.</summary>
    public int LabelPower { get; }
    /// <summary>Order of the subgroup fixing the lift under the allowed central translations.</summary>
    public int Stabilizer { get; }
    /// <summary>Centralizer order in the selected rational group.</summary>
    public LaurentPolynomial CentralizerOrder { get; }

    internal DeterminantClassFamily(DeterminantProfile profile, int position, int obstruction, int exponent,
        int markCount, int power, int stabilizer, LaurentPolynomial multiplicity, LaurentPolynomial centralizer)
        : base(profile, position, FormattableString.Invariant($" obstruction {obstruction} mark {power}/{markCount}"), multiplicity)
    {
        (Obstruction, DeterminantExponent) = (obstruction, exponent);
        (MarkCount, LabelPower, Stabilizer, CentralizerOrder) = (markCount, power, stabilizer, centralizer);
    }
}

using System.Globalization;

namespace Chevie;

/// <summary>One formal power in a marked determinant argument or reciprocal trace.</summary>
/// <param name="Orbit">Class mark xᵢ, or null for a constant.</param>
/// <param name="FieldDegree">Degree of the field of xᵢ, or one for a constant.</param>
/// <param name="FrobeniusPower">Number of q-Frobenius steps on xᵢ.</param>
/// <param name="Root">Constant +1 or −1, or null for an orbit.</param>
/// <param name="NormFromDegree">Source degree of a split norm, or null when absent.</param>
/// <param name="NormToDegree">Target degree of the norm, or null when absent.</param>
/// <param name="InvertedInNorm">Whether the input to the norm is inverted after Frobenius.</param>
/// <param name="Exponent">Signed power applied last, after the optional norm.</param>
public readonly record struct SpDeterminantPower(string? Orbit, long FieldDegree, int FrobeniusPower,
    int? Root, int? NormFromDegree, int? NormToDegree, bool InvertedInNorm, int Exponent)
{
    internal static SpDeterminantPower FromAtom(SpTorusCharacterAtom atom) =>
        new(atom.Orbit, atom.FieldDegree, atom.FrobeniusPower, atom.Root, null, null, false, atom.Inverted ? -1 : 1);

    // Preserve TsChevie expressionKey order by node kind, then nested argument
    // and decimal fields. Terminate fields before the next digit in ordinal order.
    internal string Key(bool normalizedNorm = false)
    {
        var key = Root.HasValue ? "constant" + Number(Root.Value) : "eigenvalue" + Orbit + "!" + Number(FieldDegree);
        if (normalizedNorm && NormFromDegree is int source && NormToDegree is int target)
        {
            key = "norm" + key + Number(source) + Number(target);
            if (FrobeniusPower != 0) key = "frobenius" + key + Number(FrobeniusPower);
        }
        else
        {
            if (FrobeniusPower != 0) key = "frobenius" + key + Number(FrobeniusPower);
            if (InvertedInNorm) key = "power" + key + Number(-1);
            if (NormFromDegree is int from && NormToDegree is int to) key = "norm" + key + Number(from) + Number(to);
        }
        return Exponent == 1 ? key : "power" + key + Number(Exponent);

        static string Number(long n) => n.ToString(CultureInfo.InvariantCulture) + "!";
    }
}

/// <summary>A collected coefficient times one determinant character evaluation per dual factor.</summary>
public sealed class SpCharacterTerm
{
    /// <summary>The exact polynomial in q after combining equal marked arguments.</summary>
    public LaurentPolynomial Coefficient { get; }

    /// <summary>
    /// Argument i is the product of the displayed powers for factor i in
    /// <see cref="SpLeviCharacterExpression.Factors"/>. Characteristic-two selectors
    /// use Character.Inputs order. The identity is the constant +1.
    /// </summary>
    public IReadOnlyList<IReadOnlyList<SpDeterminantPower>> Arguments { get; }

    internal SpCharacterTerm(LaurentPolynomial coefficient, SpDeterminantPower[][] arguments)
    {
        Coefficient = coefficient;
        Arguments = Array.AsReadOnly(arguments.Select(Array.AsReadOnly).ToArray());
    }
}

// Determinant transport follows EvenCharacterExpansion.ts and
// SymbolicElementArithmetic.ts in TsChevie (MIT, see PROVENANCE.md).
internal sealed class SpDeterminant
{
    private readonly Dictionary<SpDeterminantPower, int> powers = [];
    private int sign = 1;
    private bool normalizedNorm;

    internal void Add(SpCharacterFactor factor, SpTorusCharacterAtom atom, int traceDegree, bool foldNorms = false)
    {
        normalizedNorm = foldNorms;
        var length = atom.TorusDegree / factor.Degree;
        if (atom.Root == 1) return;
        if (foldNorms && factor.Sign == 1 && length > 1 &&
            (atom.Root != null || factor.Degree % traceDegree == 0))
        {
            if (atom.Root == -1) { if (length % 2 == 1) sign = -sign; return; }
            var fixedByReturn = atom.FieldDegree == traceDegree || factor.Degree / traceDegree % 2 == 0;
            if (fixedByReturn)
                Accumulate(new(atom.Orbit, atom.FieldDegree, atom.FrobeniusPower, null,
                    null, null, false, 1), atom.Inverted ? -length : length);
            return;
        }
        if (factor.Sign == 1 && length > 1)
        {
            // A split determinant keeps the formal norm, even on a proper
            // subfield. Its input can itself be a reciprocal.
            Accumulate(new(atom.Orbit, atom.FieldDegree,
                foldNorms ? atom.FrobeniusPower % factor.Degree : atom.FrobeniusPower, atom.Root,
                atom.TorusDegree, factor.Degree, !foldNorms && atom.Inverted, 1),
                foldNorms && atom.Inverted ? -1 : 1);
            return;
        }
        if (atom.Root == -1)
        {
            if (length % 2 != 0) sign = -sign;
            return;
        }

        // The GU return sends x to F^d(x)^{-1}. On a nonsplit class
        // primary of trace degree e, crossing e steps also inverts x.
        for (var j = 0; j < length; j++)
        {
            var power = atom.FrobeniusPower + (long)factor.Degree * j;
            var reciprocal = atom.Inverted ^ (j % 2 != 0);
            if (atom.FieldDegree != traceDegree && (power / traceDegree) % 2 != 0)
                reciprocal = !reciprocal;
            Accumulate(new(atom.Orbit, atom.FieldDegree, (int)(power % traceDegree), null,
                null, null, false, 1), reciprocal ? -1 : 1);
        }
    }

    private void Accumulate(SpDeterminantPower atom, int exponent) =>
        powers[atom] = powers.GetValueOrDefault(atom) + exponent;

    internal (string Key, SpDeterminantPower[] Powers) Product()
    {
        var product = powers.Where(p => p.Value != 0).Select(p => p.Key with { Exponent = p.Value }).ToList();
        if (sign == -1 || product.Count == 0) product.Add(new(null, 1, 0, sign, null, null, false, 1));
        var sorted = product.Select(p => (Key: p.Key(normalizedNorm), Power: p)).OrderBy(p => p.Key, StringComparer.Ordinal).ToArray();
        // A further product factor sorts before the closing delimiter.
        var key = sorted.Length == 1 ? sorted[0].Key : "product" + string.Join(',', sorted.Select(p => p.Key)) + "}";
        return (key, sorted.Select(p => p.Power).ToArray());
    }
}

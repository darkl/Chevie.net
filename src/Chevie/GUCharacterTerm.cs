using System.Globalization;
using System.Numerics;

namespace Chevie;

/// <summary>A signed power of a conjugated field norm in a GU determinant argument.</summary>
/// <remarks>
/// Write F(x) = x^q. Start with the representative x, or with 1/F^k(x) if
/// <see cref="InverseConjugatePower"/> is k &gt; 0. Take the indicated field norm,
/// apply the outer Frobenius power, then raise the result to <see cref="Exponent"/>.
/// Keeping the inner conjugate separate preserves the original formal norm arguments.
/// </remarks>
/// <param name="Orbit">Name of the class representative x.</param>
/// <param name="FieldDegree">Containing field degree over F_q, as in <see cref="GUPrimary.FieldDegree"/>.</param>
/// <param name="NormDegree">Target field degree of the norm. Equal degrees give the identity.</param>
/// <param name="InverseConjugatePower">Zero for x, otherwise the odd power k in the inverse conjugate.</param>
/// <param name="FrobeniusPower">Ordinary q-Frobenius power after taking the norm.</param>
/// <param name="Exponent">Nonzero signed exponent of the resulting factor.</param>
public readonly record struct GUNormPower(string Orbit, long FieldDegree, long NormDegree,
    int InverseConjugatePower, long FrobeniusPower, int Exponent);

/// <summary>A polynomial coefficient times a product of formal GU character evaluations.</summary>
public sealed class GUCharacterTerm
{
    /// <summary>The exact coefficient in q after collecting equal arguments.</summary>
    public LaurentPolynomial Coefficient { get; }

    /// <summary>
    /// Argument j is the product of its signed norm powers, with an empty product equal to one.
    /// Apply character j from <see cref="GUCharacterExpression.Factors"/> to that product.
    /// </summary>
    public IReadOnlyList<IReadOnlyList<GUNormPower>> Arguments { get; }

    internal GUCharacterTerm(LaurentPolynomial coefficient, GUNormPower[][] arguments)
    {
        Coefficient = coefficient;
        Arguments = Array.AsReadOnly(arguments.Select(Array.AsReadOnly).ToArray());
    }

    internal static GUNormPower[][] Normalize(IReadOnlyList<TypeADualFactor> factors,
        ReadOnlySpan<TypeATorusPoint> atoms)
    {
        var result = new GUNormPower[factors.Count][];
        var i = 0;
        for (var j = 0; j < factors.Count; j++)
        {
            var f = factors[j];
            var powers = new Dictionary<GUNormPower, int>();
            while (i < atoms.Length && atoms[i].Character == f.Character)
                AddDeterminant(powers, atoms[i++], f.Degree);

            // SymbolicElementArithmetic.ts sorts products by expression kind, then
            // recursively by the argument. Inverse powers also follow bare factors.
            result[j] = powers.Where(pair => pair.Value != 0)
                .Select(pair => pair.Key with { Exponent = pair.Value })
                .OrderBy(p => p.Exponent != 1)
                .ThenBy(p => p.FrobeniusPower != 0 ? 1 : p.FieldDegree == p.NormDegree ? 0 : 2)
                .ThenBy(p => p.FieldDegree != p.NormDegree)
                .ThenBy(p => p.InverseConjugatePower != 0)
                .ThenBy(p => p.Orbit, StringComparer.InvariantCulture)
                .ThenBy(p => p.Orbit, StringComparer.Ordinal)
                .ThenBy(p => p.InverseConjugatePower.ToString(CultureInfo.InvariantCulture), StringComparer.Ordinal)
                .ThenBy(p => p.FrobeniusPower.ToString(CultureInfo.InvariantCulture), StringComparer.Ordinal)
                .ToArray();
        }
        return result;
    }

    // LinearCharacterExpansion.ts (MIT, see PROVENANCE.md). For an odd target d
    // and odd cycle L, use the norm from 2L to 2d. For odd d and even L the
    // determinant is b/F^d(b), where b is the norm from L to 2d.
    private static void AddDeterminant(Dictionary<GUNormPower, int> powers, TypeATorusPoint a, int d)
    {
        var field = a.OrbitDegree % 2 == 0 ? a.OrbitDegree : 2L * a.OrbitDegree;
        var target = d % 2 == 0 ? d : 2L * d;
        var length = a.TorusDegree % 2 == 0 ? a.TorusDegree : 2L * a.TorusDegree;
        var common = (long)BigInteger.GreatestCommonDivisor(field, target);
        var exponent = checked((int)(length / field / (target / common)));

        // Restrict the field norm to the marked eigenvalue's containing field.
        // A bare Frobenius commutes past the norm. An inverted conjugate stays
        // inside a proper norm in the reference expression tree.
        var inverted = a.FrobeniusPower % 2 != 0;
        var inner = inverted && common != field ? a.FrobeniusPower : 0;
        var phase = inner == 0 ? a.FrobeniusPower : 0;
        if (inverted && inner == 0) exponent = -exponent;
        Add(phase, exponent);
        if (d % 2 != 0 && a.TorusDegree % 2 == 0) Add((long)phase + d, -exponent);

        void Add(long power, int multiplicity)
        {
            power %= common;
            // For odd period e the representative satisfies F^e(x) = 1/x.
            if (common == field && a.OrbitDegree % 2 != 0 && power >= a.OrbitDegree)
            {
                power -= a.OrbitDegree;
                multiplicity = -multiplicity;
            }
            var key = new GUNormPower(a.Orbit, field, common, inner, power, 1);
            powers[key] = powers.GetValueOrDefault(key) + multiplicity;
        }
    }
}

using System.Numerics;

namespace Chevie;

/// <summary>One factor F^k(N(x))^m of a formal determinant argument, where F(x) = x^q.</summary>
/// <param name="Orbit">Name of the class representative x.</param>
/// <param name="OrbitDegree">Degree of the source field of the norm N.</param>
/// <param name="NormDegree">Degree of the target subfield. Equal source and target degrees give the identity.</param>
/// <param name="FrobeniusPower">Power k of Frobenius after taking the norm.</param>
/// <param name="Exponent">Positive multiplicity m of this factor in the product.</param>
public readonly record struct GLNormPower(
    string Orbit, int OrbitDegree, int NormDegree, int FrobeniusPower, int Exponent);

/// <summary>One coefficient times a product of character evaluations in a GL ordinary character value.</summary>
public sealed class GLCharacterTerm
{
    /// <summary>The exact coefficient in q after collecting equal arguments.</summary>
    public LaurentPolynomial Coefficient { get; }

    /// <summary>
    /// Argument j is the product of its norm powers, with equal factors collected by exponent.
    /// Apply character j from <see cref="GLCharacterExpression.Factors"/> to that product.
    /// </summary>
    public IReadOnlyList<IReadOnlyList<GLNormPower>> Arguments { get; }

    internal GLCharacterTerm(LaurentPolynomial coefficient, GLNormPower[][] arguments)
    {
        Coefficient = coefficient;
        Arguments = Array.AsReadOnly(arguments.Select(Array.AsReadOnly).ToArray());
    }

    // LinearCharacterExpansion.ts and SymbolicElementArithmetic.ts (MIT, see PROVENANCE.md).
    // For a cycle of length L and fields of degrees E and D, the restricted norm is
    // N_(E/gcd(E,D)) raised to L/lcm(E,D). Only the Frobenius phase modulo gcd(E,D) remains.
    internal static GLNormPower[][] Normalize(IReadOnlyList<GLCharacterFactor> factors,
        ReadOnlySpan<GLTorusCharacterAtom> atoms)
    {
        var result = new GLNormPower[factors.Count][];
        var i = 0;
        for (var j = 0; j < factors.Count; j++)
        {
            var f = factors[j];
            var powers = new Dictionary<GLNormPower, int>();
            while (i < atoms.Length && atoms[i].Character == f.Character)
            {
                var a = atoms[i++];
                var common = (int)BigInteger.GreatestCommonDivisor(a.OrbitDegree, f.Degree);
                var exponent = a.TorusDegree / a.OrbitDegree / (f.Degree / common);
                var key = new GLNormPower(a.Orbit, a.OrbitDegree, common, a.FrobeniusPower % common, 1);
                powers[key] = powers.GetValueOrDefault(key) + exponent;
            }

            // The reference sorts product nodes by kind, with powers following bare atoms.
            result[j] = powers.Select(pair => pair.Key with { Exponent = pair.Value })
                .OrderBy(p => p.Exponent > 1)
                .ThenBy(p => p.FrobeniusPower != 0 ? 1 : p.OrbitDegree == p.NormDegree ? 0 : 2)
                .ThenBy(p => p.OrbitDegree != p.NormDegree)
                .ThenBy(p => p.Orbit, StringComparer.InvariantCulture)
                .ThenBy(p => p.Orbit, StringComparer.Ordinal)
                .ThenBy(p => p.FrobeniusPower.ToString(System.Globalization.CultureInfo.InvariantCulture), StringComparer.Ordinal)
                .ToArray();
        }
        return result;
    }
}

using System.Numerics;

namespace Chevie;

/// <summary>A symbolic ordinary character of PGL(n, q) evaluated using a marked GL(n, q) lift.</summary>
/// <remarks>
/// The expression is conditional on a trivial central character and the declared scalar stabilizer.
/// Multiplying every eigenvalue by a base-field scalar c multiplies argument j by c raised to
/// <see cref="ScalarWeights"/>[j]. Under the central-character condition these factors cancel
/// in each term. The GL coefficients and degree therefore descend unchanged.
/// </remarks>
public sealed class PGLCharacterExpression
{
    /// <summary>The GL expression with the supplied class, dual factors and orbit conditions.</summary>
    public GLCharacterExpression Lift { get; }

    /// <summary>Required order of the base-field scalars preserving the spectrum with its Jordan partitions.</summary>
    public int ScalarOrder { get; }

    /// <summary>Dual partition sizes in factor order, giving the exponents of the common scalar.</summary>
    public IReadOnlyList<int> ScalarWeights { get; }

    /// <summary>The modulus q − 1 of the trivial central-character condition.</summary>
    public LaurentPolynomial ScalarModulus { get; } = LaurentPolynomial.Variable - 1;

    /// <summary>The degree of the descending character.</summary>
    public LaurentPolynomial Degree => Lift.Degree;

    /// <summary>The ordered GL terms on the supplied lift, with no scalar stabilizer multiplier.</summary>
    public IReadOnlyList<GLCharacterTerm> Terms => Lift.Terms;

    /// <summary>Builds the projective expression and records its scalar conditions without choosing q.</summary>
    /// <param name="label">A rational Jordan class representing a GL lift.</param>
    /// <param name="factors">The dual orbit labels of the GL character, in argument order.</param>
    /// <param name="scalarOrder">A positive divisor of n. Realization of this order depends on the actual eigenvalues.</param>
    /// <param name="maximumTerms">Bound on the GL torus expansion and matches before cancellation.</param>
    /// <remarks>
    /// Construction checks divisibility of the scalar order and validates the GL labels.
    /// Use <see cref="ValidateCharacterExponents"/> for the character conditions at a supplied q.
    /// The actual class stabilizer remains an assumption on the lift.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class, factor list or a factor is null.</exception>
    /// <exception cref="ArgumentException">Dual names repeat or their weighted sizes do not fill the dimension.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The scalar order is invalid or the term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">The GL expansion exceeds the term limit.</exception>
    public PGLCharacterExpression(GLJordanClass label, IReadOnlyList<GLCharacterFactor> factors,
        int scalarOrder, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        if (scalarOrder < 1 || label.Dimension % scalarOrder != 0)
            throw new ArgumentOutOfRangeException(nameof(scalarOrder), "The scalar order must be a positive divisor of n.");
        ScalarOrder = scalarOrder;
        Lift = new GLCharacterExpression(label, factors, maximumTerms);
        ScalarWeights = Array.AsReadOnly(Lift.Factors.Select(f => f.Multiplicity).ToArray());
    }

    /// <summary>Checks full and disjoint dual orbits and triviality on the GL center for supplied exponents.</summary>
    /// <remarks>
    /// The caller supplies a prime power q. This checks only the character conditions. The orbit
    /// and scalar stabilizer conditions on the class remain formal. No eigenvalues are required.
    /// </remarks>
    /// <param name="fieldSize">The prime power q, assumed to be valid.</param>
    /// <param name="exponents">One integer per dual factor of degree d, taken modulo q^d − 1.</param>
    /// <exception cref="ArgumentNullException">The exponent list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is below two.</exception>
    /// <exception cref="ArgumentException">The exponent count differs from the factor count, a dual orbit
    /// is short or overlaps another, or the weighted sum is nonzero modulo q − 1.</exception>
    public void ValidateCharacterExponents(BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(fieldSize, new BigInteger(2));
        ArgumentNullException.ThrowIfNull(exponents);
        if (exponents.Count != Lift.Factors.Count)
            throw new ArgumentException("Supply one exponent per dual orbit.", nameof(exponents));

        // LinearCharacterDomain.ts (MIT, see PROVENANCE.md). Multiplication by q permutes
        // the supplied exponents modulo q^d - 1. A repeat detects a short or overlapping orbit.
        var seen = new HashSet<(int Degree, BigInteger Residue)>();
        var central = BigInteger.Zero;
        for (var i = 0; i < exponents.Count; i++)
        {
            var degree = Lift.Factors[i].Degree;
            var modulus = BigInteger.Pow(fieldSize, degree) - 1;
            var residue = exponents[i] % modulus;
            if (residue.Sign < 0) residue += modulus;
            central += ScalarWeights[i] * residue;
            for (var j = 0; j < degree; j++)
            {
                if (!seen.Add((degree, residue)))
                    throw new ArgumentException("Dual orbits must have their full periods and be disjoint.", nameof(exponents));
                residue = residue * fieldSize % modulus;
            }
        }
        if (central % (fieldSize - 1) != 0)
            throw new ArgumentException("The GL character must be trivial on the center to descend to PGL.", nameof(exponents));
    }
}

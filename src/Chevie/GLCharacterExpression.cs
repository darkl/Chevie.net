namespace Chevie;

/// <summary>A symbolic ordinary irreducible character of GL(n, q) evaluated on one rational Jordan class.</summary>
/// <remarks>
/// Supply one factor per distinct dual orbit. Each dual period is an assumption on the formal character.
/// Both class and dual labels are formal. The value is the sum of <see cref="Terms"/> in
/// order of first appearance of each argument tuple, with zero coefficients omitted.
/// </remarks>
public sealed class GLCharacterExpression
{
    /// <summary>The class being evaluated, including its separate orbit conditions.</summary>
    public GLJordanClass Class { get; }

    /// <summary>Dual character labels in the supplied order, parallel to each term's arguments.</summary>
    public IReadOnlyList<GLCharacterFactor> Factors { get; }

    /// <summary>Pairs of zero-based indices whose equal-length dual orbits must be disjoint.</summary>
    public IEnumerable<(int Left, int Right)> DistinctOrbitPairs
    {
        get
        {
            for (var i = 0; i < Factors.Count; i++)
                for (var j = i + 1; j < Factors.Count; j++)
                    if (Factors[i].Degree == Factors[j].Degree)
                        yield return (i, j);
        }
    }

    /// <summary>The character degree as a polynomial in q, independent of the supplied class.</summary>
    public LaurentPolynomial Degree { get; }

    /// <summary>Exact signed coefficients and formal character arguments. The empty sum is zero.</summary>
    public IReadOnlyList<GLCharacterTerm> Terms { get; }

    /// <summary>Evaluates the dual partition label by a signed symmetric-group average of torus sums.</summary>
    /// <param name="label">A rational Jordan class in GL(n, q).</param>
    /// <param name="factors">Distinct dual orbit labels of total weighted dimension n.</param>
    /// <param name="maximumTerms">Positive bound on both torus choices and matched points before collection.</param>
    /// <remarks>
    /// Argument j in each term belongs to factor j. The dual names must be distinct within
    /// this row. Their disjointness conditions are separate from the class orbit conditions.
    /// See <see cref="DistinctOrbitPairs"/> and <see cref="GLJordanClass.OrbitConditions"/>.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class, factor list or a factor is null.</exception>
    /// <exception cref="ArgumentException">Dual names repeat or the total dimension differs from n.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">A term limit is exceeded.</exception>
    public GLCharacterExpression(GLJordanClass label, IReadOnlyList<GLCharacterFactor> factors,
        int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(factors);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Class = label;
        Factors = GLOrbitLabels.Snapshot(factors, label.Dimension, f => (f.Character, f.Degree, f.Multiplicity),
            nameof(factors), "Dual character names must be distinct.", "The dual row must fill the class dimension.");

        Terms = Expand(maximumTerms);
        Degree = CharacterDegree();
    }

    // Cancel the dual centralizer order against the local hook-degree numerators.
    // Split type-A hook formula from TypeADegrees.ts (MIT, see PROVENANCE.md).
    private LaurentPolynomial CharacterDegree()
    {
        var q = LaurentPolynomial.Variable;
        var numerator = LaurentPolynomial.One;
        for (var k = 1; k <= Class.Dimension; k++) numerator *= q.Pow(k) - 1;
        var denominator = LaurentPolynomial.One;
        var shift = 0;
        foreach (var f in Factors)
        {
            var parts = f.Partition;
            for (var i = 0; i < parts.Count; i++)
            {
                shift = checked(shift + f.Degree * i * parts[i]);
                for (var j = 0; j < parts[i]; j++)
                {
                    var hook = parts[i] - j;
                    for (var r = i + 1; r < parts.Count && parts[r] > j; r++) hook++;
                    denominator *= q.Pow(f.Degree * hook) - 1;
                }
            }
        }
        return q.Pow(shift) * numerator.DivideExact(denominator);
    }

    // LinearCharacterExpansion.ts (MIT, see PROVENANCE.md). For each dual factor use
    // chi_lambda(rho) / z_rho and replace each relative cycle r by a cycle of length d*r.
    private IReadOnlyList<GLCharacterTerm> Expand(int maximumTerms)
    {
        var symmetric = new SymmetricCharacters();
        var choices = new List<(TypeATorusCycle[] Cycles, Rational Weight)>[Factors.Count];
        var count = 1;
        var sign = 1;
        for (var j = 0; j < Factors.Count; j++)
        {
            var factor = Factors[j];
            var shape = factor.Partition.ToArray();
            if ((factor.Degree - 1) * factor.Multiplicity % 2 != 0) sign = -sign;
            choices[j] = [];
            foreach (var cycles in symmetric.Partitions(factor.Multiplicity))
            {
                var trace = symmetric.Character(shape, cycles);
                if (trace.IsZero) continue;
                var weight = new Rational(trace, SymmetricCharacters.Centralizer(cycles));
                var torus = cycles.Select(r => new TypeATorusCycle(r * factor.Degree, factor.Character)).ToArray();
                choices[j].Add((torus, weight));
                if (choices[j].Count > maximumTerms / count)
                    throw new InvalidOperationException("The GL torus expansion exceeds maximumTerms.");
            }
            count *= choices[j].Count;
        }

        // Keep zero partial sums until all torus choices have contributed. A later
        // contribution to the same argument tuple must retain its original position.
        var sums = new OrderedDictionary<GLNormPower[][], LaurentPolynomial>(new ArgumentComparer());
        var points = new TypeATorusPoints(Class.Data);
        var torusCycles = new List<TypeATorusCycle>();
        var matched = 0;
        void Visit(int j, Rational weight)
        {
            if (j == Factors.Count)
            {
                points.Visit(torusCycles, interleavePhases: true,
                    (coefficient, atoms) =>
                    {
                        if (matched++ >= maximumTerms)
                            throw new InvalidOperationException("The GL point expansion exceeds maximumTerms.");
                        var key = GLCharacterTerm.Normalize(Factors, atoms);
                        sums[key] = sums.GetValueOrDefault(key, LaurentPolynomial.Zero) + coefficient * weight;
                    });
                return;
            }

            foreach (var (cycles, scale) in choices[j])
            {
                var start = torusCycles.Count;
                torusCycles.AddRange(cycles);
                Visit(j + 1, weight * scale);
                torusCycles.RemoveRange(start, cycles.Length);
            }
        }

        Visit(0, sign);
        return Array.AsReadOnly(sums.Where(pair => !pair.Value.IsZero)
            .Select(pair => new GLCharacterTerm(pair.Value, pair.Key)).ToArray());
    }

    private sealed class ArgumentComparer : IEqualityComparer<GLNormPower[][]>
    {
        public bool Equals(GLNormPower[][]? x, GLNormPower[][]? y) =>
            System.Collections.StructuralComparisons.StructuralEqualityComparer.Equals(x, y);

        public int GetHashCode(GLNormPower[][] obj) =>
            System.Collections.StructuralComparisons.StructuralEqualityComparer.GetHashCode(obj);
    }
}

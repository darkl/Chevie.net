using System.Numerics;

namespace Chevie;

// GL and GU use the same symmetric-group transform, with separate determinant
// normalizations. See LinearCharacterExpansion.ts (MIT, see PROVENANCE.md).
internal sealed class TypeACharacterExpansion(int dimension, TypeAJordanData label,
    IReadOnlyList<TypeADualFactor> factors)
{
    internal IReadOnlyList<TypeADualFactor> Factors => factors;

    private IEnumerable<(int Degree, IReadOnlyList<int> Partition)> Shapes =>
        factors.Select(f => (f.Degree, f.Partition));

    // Keep the exponent order and Frobenius action of the original character label.
    internal TypeADualSpectrum CheckedSpectrum(BigInteger fieldSize, IReadOnlyList<BigInteger> exponents) =>
        new(Shapes.ToArray(), fieldSize, exponents, label.Unitary);

    internal IEnumerable<(int Left, int Right)> DistinctOrbitPairs
    {
        get
        {
            for (var i = 0; i < factors.Count; i++)
                for (var j = i + 1; j < factors.Count; j++)
                    if (factors[i].Degree == factors[j].Degree)
                        yield return (i, j);
        }
    }

    // Each hook of length h contributes q^(d*h) − s^(d*h), with s = −1 for GU.
    // The local hook numerators cancel the dual centralizer order products.
    internal LaurentPolynomial CharacterDegree() =>
        CharacterDegree(dimension, label.Unitary, Shapes);

    internal static LaurentPolynomial CharacterDegree(int n, bool unitary,
        IEnumerable<(int Degree, IReadOnlyList<int> Partition)> spectrum)
    {
        var q = LaurentPolynomial.Variable;
        var numerator = LaurentPolynomial.One;
        for (var k = 1; k <= n; k++) numerator *= TypeAJordanData.FixedPoints(k, unitary);
        var denominator = LaurentPolynomial.One;
        var shift = 0;
        foreach (var f in spectrum)
        {
            var parts = f.Partition;
            for (var i = 0; i < parts.Count; i++)
            {
                shift = checked(shift + f.Degree * i * parts[i]);
                for (var j = 0; j < parts[i]; j++)
                {
                    var hook = parts[i] - j;
                    for (var r = i + 1; r < parts.Count && parts[r] > j; r++) hook++;
                    denominator *= TypeAJordanData.FixedPoints(f.Degree * hook, unitary);
                }
            }
        }
        return q.Pow(shift) * numerator.DivideExact(denominator);
    }

    // Lusztig–Srinivasan normalization for odd-period unitary factors.
    internal static long PartitionPairs(IEnumerable<int> parts) => parts.Sum(k => (long)k * (k - 1) / 2);

    internal int WeylSign()
    {
        long exponent = label.Unitary ? dimension / 2 : 0;
        foreach (var f in factors)
        {
            if (f.Degree % 2 == 0) exponent += f.Multiplicity;
            else if (label.Unitary) exponent += PartitionPairs(f.Partition);
        }
        return exponent % 2 == 0 ? 1 : -1;
    }

    // For each dual factor use
    // chi_lambda(rho) / z_rho and replace each relative cycle r by a cycle of length d*r.
    internal IReadOnlyList<TTerm> Expand<TPower, TTerm>(int maximumTerms,
        Func<IReadOnlyList<TypeADualFactor>, ReadOnlySpan<TypeATorusPoint>, TPower[][]> normalize,
        Func<LaurentPolynomial, TPower[][], TTerm> createTerm)
    {
        var symmetric = new SymmetricCharacters();
        var choices = new List<(TypeATorusCycle[] Cycles, Rational Weight)>[factors.Count];
        var count = 1;
        for (var j = 0; j < factors.Count; j++)
        {
            var factor = factors[j];
            var shape = factor.Partition.ToArray();
            choices[j] = [];
            foreach (var cycles in symmetric.Partitions(factor.Multiplicity))
            {
                var trace = symmetric.Character(shape, cycles);
                if (trace.IsZero) continue;
                var weight = new Rational(trace, SymmetricCharacters.Centralizer(cycles));
                var torus = cycles.Select(r => new TypeATorusCycle(r * factor.Degree, factor.Character)).ToArray();
                choices[j].Add((torus, weight));
                if (choices[j].Count > maximumTerms / count)
                    throw new InvalidOperationException("The torus expansion exceeds maximumTerms.");
            }
            count *= choices[j].Count;
        }

        // Keep zero partial sums until all torus choices have contributed. A later
        // contribution to the same argument tuple must retain its original position.
        var sums = new OrderedDictionary<TPower[][], LaurentPolynomial>(new ArgumentComparer<TPower>());
        var points = new TypeATorusPoints(label);
        var torusCycles = new List<TypeATorusCycle>();
        var matched = 0;
        void Visit(int j, Rational weight)
        {
            if (j == factors.Count)
            {
                points.Visit(torusCycles, interleavePhases: true,
                    (coefficient, atoms) =>
                    {
                        if (matched++ >= maximumTerms)
                            throw new InvalidOperationException("The point expansion exceeds maximumTerms.");
                        var key = normalize(factors, atoms);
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

        Visit(0, WeylSign());
        return Array.AsReadOnly(sums.Where(pair => !pair.Value.IsZero)
            .Select(pair => createTerm(pair.Value, pair.Key)).ToArray());
    }

    private sealed class ArgumentComparer<TPower> : IEqualityComparer<TPower[][]>
    {
        public bool Equals(TPower[][]? x, TPower[][]? y) =>
            System.Collections.StructuralComparisons.StructuralEqualityComparer.Equals(x, y);

        public int GetHashCode(TPower[][] obj) =>
            System.Collections.StructuralComparisons.StructuralEqualityComparer.GetHashCode(obj);
    }
}

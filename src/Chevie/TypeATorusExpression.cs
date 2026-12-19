namespace Chevie;

// The GL and GU charts use different Frobenius permutations and term orders.
// Both attach one character parameter to each physical cycle of the natural weights.
internal sealed class TypeATorusExpression<TTerm>
{
    internal TorusChart Chart { get; }
    internal IReadOnlyList<TTerm> Terms { get; }
    internal LaurentPolynomial TrivialCharacterValue { get; }

    internal TypeATorusExpression(int dimension, TypeAJordanData label, IReadOnlyList<int> word,
        IReadOnlyList<string> characters, int maximumTerms,
        Func<LaurentPolynomial, ReadOnlySpan<TypeATorusPoint>, TTerm> createTerm)
    {
        ArgumentNullException.ThrowIfNull(word);
        ArgumentNullException.ThrowIfNull(characters);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Chart = TorusChart.TypeA(dimension, word, characters, label.Unitary);

        var terms = new List<TTerm>();
        var total = LaurentPolynomial.Zero;
        var cycles = Chart.Degrees.Select((d, i) => new TypeATorusCycle(d, Chart.Characters[i])).ToArray();
        new TypeATorusPoints(label).Visit(cycles, interleavePhases: label.Unitary,
            (coefficient, atoms) =>
            {
                if (terms.Count >= maximumTerms)
                    throw new InvalidOperationException("The symbolic torus sum exceeds maximumTerms.");
                terms.Add(createTerm(coefficient, atoms));
                total += coefficient;
            });
        Terms = terms.AsReadOnly();
        TrivialCharacterValue = total;
    }
}

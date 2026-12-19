namespace Chevie;

// The GL and GU charts use different Frobenius permutations and term orders.
// Both attach one character parameter to each physical cycle of the natural weights.
internal sealed class TypeATorusExpression<TTerm>
{
    internal IReadOnlyList<IReadOnlyList<int>> TorusCycles { get; }
    internal IReadOnlyList<int> TorusDegrees { get; }
    internal IReadOnlyList<string> Characters { get; }
    internal IReadOnlyList<TTerm> Terms { get; }
    internal LaurentPolynomial TrivialCharacterValue { get; }

    internal TypeATorusExpression(int dimension, TypeAJordanData label, IReadOnlyList<int> word,
        IReadOnlyList<string> characters, int maximumTerms,
        Func<LaurentPolynomial, ReadOnlySpan<TypeATorusPoint>, TTerm> createTerm)
    {
        ArgumentNullException.ThrowIfNull(word);
        ArgumentNullException.ThrowIfNull(characters);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        TorusCycles = Cycles(dimension, word, label.Unitary);
        TorusDegrees = Array.AsReadOnly(TorusCycles.Select(c => c.Count).ToArray());
        if (characters.Count != TorusCycles.Count)
            throw new ArgumentException("Supply one character name per torus cycle.", nameof(characters));
        Characters = Array.AsReadOnly(characters.ToArray());
        foreach (var name in Characters) ArgumentException.ThrowIfNullOrWhiteSpace(name, nameof(characters));
        if (label.Unitary) ValidateParameters(Characters);

        var terms = new List<TTerm>();
        var total = LaurentPolynomial.Zero;
        var cycles = TorusDegrees.Select((d, i) => new TypeATorusCycle(d, Characters[i])).ToArray();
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

    // The cyclic parameter chart of TorusCharacterCharts.ts uses independent
    // identifiers. The split GL expression accepts repeated character names.
    private static void ValidateParameters(IReadOnlyList<string> characters)
    {
        var names = new HashSet<string>(StringComparer.Ordinal);
        foreach (var name in characters)
        {
            if (!char.IsAsciiLetter(name[0]) || name.Any(c => !char.IsAsciiLetterOrDigit(c) && c != '_'))
                throw new ArgumentException("Invalid torus character identifier.", nameof(characters));
            if (!names.Add(name))
                throw new ArgumentException("Torus character identifiers must be distinct.", nameof(characters));
        }
    }

    // In the standard GL frame, swapping positions in written order gives the permutation
    // from a weight to its Frobenius successor (TsChevie GeneralLinearExpression.ts).
    private static IReadOnlyList<IReadOnlyList<int>> Cycles(int n, IReadOnlyList<int> word, bool unitary)
    {
        var next = Enumerable.Range(0, n).ToArray();
        foreach (var i in word)
        {
            if (i < 0 || i >= n - 1)
                throw new ArgumentOutOfRangeException(nameof(word), i, "Invalid adjacent transposition.");
            (next[i], next[i + 1]) = (next[i + 1], next[i]);
        }

        if (unitary)
        {
            // The GU chart follows rows of the signed Frobenius matrix. Invert
            // the word permutation and reverse the weights. Each step inverts
            // the eigenvalue, recorded separately by GUTorusCharacterAtom.
            var successor = new int[n];
            for (var i = 0; i < n; i++) successor[next[i]] = n - 1 - i;
            next = successor;
        }

        var result = new List<IReadOnlyList<int>>();
        var seen = new bool[n];
        for (var first = 0; first < n; first++)
        {
            if (seen[first]) continue;
            var cycle = new List<int>();
            for (var j = first; !seen[j]; j = next[j])
            {
                seen[j] = true;
                cycle.Add(j);
            }
            result.Add(cycle.AsReadOnly());
        }
        return result.AsReadOnly();
    }
}

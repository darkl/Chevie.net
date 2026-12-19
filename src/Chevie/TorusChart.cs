namespace Chevie;

// Cycle and character order follows GeneralLinearExpression.ts and
// SignedCycleMatching.ts in TsChevie (MIT, see PROVENANCE.md).
internal sealed class TorusChart
{
    internal IReadOnlyList<IReadOnlyList<int>> Cycles { get; }
    internal IReadOnlyList<int> Degrees { get; }
    internal IReadOnlyList<int> Signs { get; }
    internal IReadOnlyList<string> Characters { get; }

    private TorusChart(int[] successor, Func<int[], int> returnSign, IReadOnlyList<string> characters,
        bool independent)
    {
        var cycles = PermutationCycles.Of(successor).ToArray();
        Cycles = Array.AsReadOnly(cycles.Select(Array.AsReadOnly).ToArray());
        Degrees = Array.AsReadOnly(cycles.Select(c => c.Length).ToArray());
        Signs = Array.AsReadOnly(cycles.Select(returnSign).ToArray());
        Characters = TorusCharacterLabels.Copy(characters, cycles.Length, independent);
    }

    internal IReadOnlyList<LaurentPolynomial> CharacterModuli() =>
        Array.AsReadOnly(Degrees.Select((length, i) => LaurentPolynomial.Variable.Pow(length) - Signs[i]).ToArray());

    internal static TorusChart TypeA(int dimension, IReadOnlyList<int> word,
        IReadOnlyList<string> characters, bool unitary)
    {
        // In GL the word permutation directly gives the successor of each weight.
        var next = Enumerable.Range(0, dimension).ToArray();
        foreach (var i in word)
        {
            if (i < 0 || i >= dimension - 1)
                throw new ArgumentOutOfRangeException(nameof(word), i, "Invalid adjacent transposition.");
            (next[i], next[i + 1]) = (next[i + 1], next[i]);
        }
        if (!unitary) return new(next, _ => 1, characters, independent: false);

        // GU follows the inverse permutation with reversed weights. Each step
        // inverts the eigenvalue, so odd cycles have negative return.
        var successor = new int[dimension];
        for (var i = 0; i < dimension; i++) successor[next[i]] = dimension - 1 - i;
        return new(successor, c => c.Length % 2 == 0 ? 1 : -1, characters, independent: true);
    }

    internal static TorusChart Symplectic(int rank, IReadOnlyList<int> word, IReadOnlyList<string> characters)
    {
        // Read the torus action by rows. Swapping two rows also moves their
        // signs. The return sign is the product of the signs along a cycle.
        var next = Enumerable.Range(0, rank).ToArray();
        var signs = Enumerable.Repeat(1, rank).ToArray();
        for (var k = word.Count - 1; k >= 0; k--)
        {
            var i = word[k];
            if (i < 0 || i >= rank)
                throw new ArgumentOutOfRangeException(nameof(word), i, "Invalid type C generator.");
            if (i == 0) signs[0] = -signs[0];
            else
            {
                (next[i - 1], next[i]) = (next[i], next[i - 1]);
                (signs[i - 1], signs[i]) = (signs[i], signs[i - 1]);
            }
        }
        return new(next, c => c.Aggregate(1, (sign, i) => sign * signs[i]), characters, independent: true);
    }
}

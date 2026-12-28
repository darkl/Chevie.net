namespace Chevie;

// Cycle and character order follows GeneralLinearExpression.ts and
// SignedCycleMatching.ts in TsChevie (MIT, see PROVENANCE.md).
internal sealed class TorusChart
{
    internal IReadOnlyList<int> Images { get; }
    internal IReadOnlyList<bool> OddFrames { get; }
    internal IReadOnlyList<IReadOnlyList<int>> Cycles { get; }
    internal IReadOnlyList<int> Degrees { get; }
    internal IReadOnlyList<int> Signs { get; }
    internal IReadOnlyList<string> Characters { get; }

    private TorusChart(int[] successor, Func<int[], int> returnSign, IReadOnlyList<string> characters,
        bool independent, int[]? edgeSigns = null)
    {
        var cycles = PermutationCycles.Of(successor).ToArray();
        Images = Array.AsReadOnly(successor.Select((next, i) => (next + 1) * (edgeSigns?[i] ?? 1)).ToArray());
        OddFrames = Array.AsReadOnly(cycles.Select(c =>
        {
            var inverted = false;
            var odd = false;
            for (var j = c.Length - 1; j > 0; j--)
            {
                inverted ^= (edgeSigns?[c[j]] ?? 1) < 0;
                odd ^= inverted;
            }
            return odd;
        }).ToArray());
        Cycles = Array.AsReadOnly(cycles.Select(Array.AsReadOnly).ToArray());
        Degrees = Array.AsReadOnly(cycles.Select(c => c.Length).ToArray());
        Signs = Array.AsReadOnly(cycles.Select(returnSign).ToArray());
        Characters = TorusCharacterLabels.Copy(characters, cycles.Length, independent);
    }

    internal IReadOnlyList<LaurentPolynomial> CharacterModuli() =>
        Array.AsReadOnly(Degrees.Select((length, i) => LaurentPolynomial.Variable.Pow(length) - Signs[i]).ToArray());

    // OrthogonalCharacterTori.ts constructs this same signed action before
    // converting it to a word. Keep its original cycle slots and character frame.
    internal static TorusChart SignedCycles(IReadOnlyList<(int Length, int Sign)> cycles, bool reversed)
    {
        var next = new List<int>();
        var signs = new List<int>();
        foreach (var (length, sign) in cycles)
        {
            var first = next.Count;
            for (var j = 0; j < length; j++)
            {
                next.Add(j + 1 == length ? first : first + j + 1);
                signs.Add(j + 1 == length ? sign : 1);
            }
        }
        if (reversed && next.Count != 0)
        {
            signs[0] *= -1;
            signs[next.IndexOf(0)] *= -1;
        }
        var edges = signs.ToArray();
        return new(next.ToArray(), c => c.Aggregate(1, (s, i) => s * edges[i]),
            Enumerable.Range(0, cycles.Count).Select(i => "t" + i).ToArray(), independent: true, edges);
    }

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
        return new(next, c => c.Aggregate(1, (sign, i) => sign * signs[i]), characters, independent: true, signs);
    }
    internal static TorusChart EvenOrthogonal(int rank, int witt, IReadOnlyList<int> word,
        IReadOnlyList<string> characters)
    {
        var next = Enumerable.Range(0, rank).ToArray();
        var signs = Enumerable.Repeat(1, rank).ToArray();
        signs[0] = witt; // The nonsplit Frobenius reverses the first defining pair.
        for (var k = word.Count - 1; k >= 0; k--)
        {
            var i = word[k];
            if (i < 0 || i >= rank) throw new ArgumentOutOfRangeException(nameof(word), i, "Invalid type D generator.");
            var left = i == 0 ? 0 : i - 1;
            var right = i == 0 ? 1 : i;
            (next[left], next[right]) = (next[right], next[left]);
            (signs[left], signs[right]) = (signs[right], signs[left]);
            if (i == 0) { signs[0] = -signs[0]; signs[1] = -signs[1]; }
        }
        return new(next, c => c.Aggregate(1, (s, i) => s * signs[i]), characters, independent: true, signs);
    }

}

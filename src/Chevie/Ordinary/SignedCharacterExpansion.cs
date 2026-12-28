namespace Chevie;

// ClassicalSymbolExpansion.ts (MIT, see PROVENANCE.md).
internal static class SignedCharacterExpansion
{
    internal static IEnumerable<(Bipartition Cycles, Rational Weight)> Terms(SignedCharacters weyl,
        Bipartition shape, bool twist = false)
    {
        foreach (var pair in weyl.Bipartitions(shape.Positive.Sum() + shape.Negative.Sum()))
        {
            var trace = weyl.Character(shape, pair);
            if (trace.IsZero) continue;
            if (twist && pair.Negative.Length % 2 != 0) trace = -trace;
            yield return (pair, new Rational(trace, pair.Centralizer()));
        }
    }
}

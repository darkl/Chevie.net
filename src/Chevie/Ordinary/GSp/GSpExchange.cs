using System.Numerics;

namespace Chevie;

// ExchangedTraces.ts (MIT, PROVENANCE.md). A return cycle doubles in length
// without changing its sign; character values on those doubled cycles realize
// the second Adams operation on the two signed alphabets.
internal static class GSpExchange
{
    private static readonly Dictionary<int, int> Signs = new() { [0] = 1, [1] = 1 };

    internal static int Sign(int height)
    {
        lock (Signs)
        {
            if (Signs.TryGetValue(height, out var sign)) return sign;
            var rank = checked(height * (height + 1) / 2);
            var data = new BCTableData(checked(2 * rank));
            var column = data.RelativeSeries(rank).Systems[0].Support.Offset;
            var block = SpSelfDualBlock.Choices(rank)[column];
            var symbols = BCCharacters.Symbols(checked(2 * rank), new SignedCharacters());
            var target = symbols.Single(s => s.Upper.Length - s.Lower.Length == 2 * height + 1);
            var key = Family(target);
            var known = Rational.Zero;
            var green = new SpTorusGreen();
            foreach (var symbol in symbols)
                if (symbol != target && Family(symbol) == key)
                    known += Almost(symbol, block, green).Evaluate(1);
            var denominator = BigInteger.One << height;
            var candidates = new[] { 1, -1 }.Where(s => !(new Rational(known.Numerator + s * known.Denominator,
                known.Denominator * denominator).Denominator.IsEven)).ToArray();
            if (candidates.Length != 1) throw new ArithmeticException("The cuspidal exchange augmentation must determine one sign.");
            return Signs[height] = candidates[0];
        }
    }

    private static string Family(BCCharacters.Symbol symbol) =>
        string.Join(',', symbol.Upper.Concat(symbol.Lower).Order());

    private static LaurentPolynomial Almost(BCCharacters.Symbol symbol, SpSelfDualBlock block, SpTorusGreen green)
    {
        var height = (symbol.Upper.Length - symbol.Lower.Length - 1) / 2;
        var localRank = height * (height + 1) / 2;
        if (localRank > block.Rank) return LaurentPolynomial.Zero;
        var shape = new Bipartition(SpSymbolFourier.Partition(symbol.Upper), SpSymbolFourier.Partition(symbol.Lower));
        var weyl = new SignedCharacters();
        var value = LaurentPolynomial.Zero;
        var local = green.SelfDual(block, localRank);
        var q = LaurentPolynomial.Variable;
        foreach (var pair in weyl.Bipartitions(block.Rank - localRank))
        {
            var doubled = new Bipartition(pair.Positive.Select(i => 2 * i).ToArray(), pair.Negative.Select(i => 2 * i).ToArray());
            var trace = weyl.Character(shape, doubled);
            if (!trace.IsZero)
                value += new Rational(trace, pair.Centralizer()) * local(pair.SignedLengths()).Substitute(q.Pow(2));
        }
        return q.Pow(localRank) * Sign(height) * value;
    }
}

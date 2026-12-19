using System.Numerics;

namespace Chevie;

// Classical symbols and family Fourier blocks follow TsChevie's ClassicalSymbols.ts
// and Chevie.jl Symbols.jl and Families.jl (MIT, see PROVENANCE.md).
// Copyright (c) 2025 Jean Michel and contributors, (c) 2026 Elad Zelingher.
internal static class BCCharacters
{
    internal sealed record Symbol(int[] Upper, int[] Lower, int? Constituent = null)
    {
        internal string Suffix => Constituent is null ? "" : "#" + Constituent;
        internal string Name => $"({PartitionLabels.Cycles(Upper)}|{PartitionLabels.Cycles(Lower)}){Suffix}";
    }

    // For defect 2k+1 the relative signed permutation group has rank n-k(k+1).
    // Use the shortest pair of beta sets with the required length difference.
    internal static Symbol[] Symbols(int rank, SignedCharacters weyl)
    {
        var symbols = new List<Symbol>();
        for (var k = 0; k * (k + 1) <= rank; k++)
        {
            var defect = 2 * k + 1;
            foreach (var pair in weyl.Bipartitions(rank - k * (k + 1)))
            {
                var (upper, lower) = pair.SymbolRows(defect, step: 1, lowerShift: 0);
                symbols.Add(new(upper, lower));
            }
        }
        return symbols.ToArray();
    }

    // Split type D uses defects divisible by four. Its defect-zero symbols
    // start in the exact order of the principal Springer correspondence.
    internal static Symbol[] TypeDSymbols(SignedBasis principal, SignedCharacters weyl)
    {
        var symbols = new List<Symbol>();
        foreach (var parameter in principal.Characters)
        {
            var (upper, lower) = parameter.Pair.SymbolRows(0, step: 1, lowerShift: 0);
            symbols.Add(new(upper, lower, parameter.Constituent));
        }
        for (var k = 1; 4 * k * k <= principal.Rank; k++)
            foreach (var pair in weyl.Bipartitions(principal.Rank - 4 * k * k))
            {
                var (upper, lower) = pair.SymbolRows(4 * k, step: 1, lowerShift: 0);
                symbols.Add(new(upper, lower));
            }
        return symbols.ToArray();
    }

    // TsChevie TwistedDSymbols.ts and Chevie.jl weyl2d.jl (Frank Luebeck,
    // 1994–2001). In odd characteristic only the preferred defect-zero
    // extensions contribute. Actual characters have defect 2 modulo 4.
    internal static (Symbol[] Symbols, LaurentPolynomial[][] Values) TwistedDRows(
        SignedBasis principal, SignedCharacters weyl, LaurentPolynomial[][] almost)
    {
        var actual = new List<Symbol>();
        for (var k = 1; k * k <= principal.Rank; k += 2)
            foreach (var pair in weyl.Bipartitions(principal.Rank - k * k))
            {
                var (upper, lower) = pair.SymbolRows(2 * k, step: 1, lowerShift: 0);
                actual.Add(new(upper, lower));
            }

        // Moving the least unpaired entry between rows preserves the multiset.
        // Pair directly in Springer order, keeping the preferred orientation.
        var preferred = principal.Characters.Select(p =>
        {
            var (upper, lower) = p.Pair.SymbolRows(0, step: 1, lowerShift: 0);
            return new Symbol(upper, lower);
        }).ToArray();
        var symbols = actual.ToArray();
        return (symbols, Transform(symbols, almost, preferred));
    }

    // A periodic symbol has two singleton families, one per constituent.
    // Otherwise the multiset of both rows determines the family. The single
    // entries carry Lusztig's M-sharp subset. In types B and C we use its complement
    // when the initial subset has odd size.
    private sealed record Parameter(int Index, string Family, HashSet<int> Selected, BigInteger Denominator);

    private static Parameter ParameterOf(Symbol symbol, int index, bool twisted)
    {
        var entries = symbol.Upper.Concat(symbol.Lower).Order().ToArray();
        var singles = entries.GroupBy(x => x).Where(g => g.Count() == 1).Select(g => g.Key).ToArray();
        // The twisted pairing uses lower-row membership on both axes.
        var row = twisted ? symbol.Lower : symbol.Upper;
        var selected = singles.Where(row.Contains).ToHashSet();
        var parity = singles.Length % 2;
        selected.SymmetricExceptWith(singles.Where((_, i) => i % 2 == parity));
        if (parity == 1 && selected.Count % 2 != 0) selected.SymmetricExceptWith(singles);
        // Integer division gives zero for a periodic symbol with no singles.
        var denominator = BigInteger.One << ((singles.Length - 1) / 2);
        return new(index, PartitionLabels.Cycles(entries) + symbol.Suffix, selected, denominator);
    }

    // The source is the full almost-character basis in characteristic two
    // and the principal columns in odd characteristic (defect one in B/C,
    // zero in D). All symbols occur on the output axis, including cuspidal rows.
    internal static LaurentPolynomial[][] Transform(Symbol[] symbols, LaurentPolynomial[][] almost,
        Symbol[]? preferred = null)
    {
        // The Fourier matrix has actual characters on rows and almost characters
        // on columns. Interchanging the axes changes the twisted rank-nine block.
        var targets = symbols.Select((s, i) => ParameterOf(s, i, preferred is not null)).ToArray();
        var sourceParameters = preferred is null ? targets.Take(almost.Length)
            : preferred.Select((s, i) => ParameterOf(s, i, twisted: true));
        var byFamily = sourceParameters.ToLookup(p => p.Family);
        var result = new LaurentPolynomial[symbols.Length][];
        foreach (var target in targets)
        {
            var sources = byFamily[target.Family];
            var row = Enumerable.Repeat(LaurentPolynomial.Zero, almost[0].Length).ToArray();
            foreach (var source in sources)
            {
                var intersection = target.Selected.Count(source.Selected.Contains);
                var weight = new Rational(intersection % 2 == 0 ? 1 : -1, target.Denominator);
                var terms = almost[source.Index];
                for (var j = 0; j < row.Length; j++)
                    if (!terms[j].IsZero) row[j] += weight * terms[j];
            }
            result[target.Index] = row;
        }
        return result;
    }
}

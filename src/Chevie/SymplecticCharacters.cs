using System.Numerics;

namespace Chevie;

// Odd-defect symbols and family Fourier blocks follow TsChevie's ClassicalSymbols.ts
// and Chevie.jl Symbols.jl and Families.jl (MIT, see PROVENANCE.md).
// Copyright (c) 2025 Jean Michel and contributors, (c) 2026 Elad Zelingher.
internal static class SymplecticCharacters
{
    internal sealed record Symbol(int[] Upper, int[] Lower)
    {
        internal string Name => $"({PartitionLabels.Cycles(Upper)}|{PartitionLabels.Cycles(Lower)})";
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

    // The multiset of both rows determines the family. The singly occurring
    // entries carry Lusztig's M-sharp subset, represented by its even complement
    // when the initial subset has odd size.
    private sealed record Parameter(int Index, string Family, HashSet<int> Selected, BigInteger Denominator);

    private static Parameter ParameterOf(Symbol symbol, int index)
    {
        var entries = symbol.Upper.Concat(symbol.Lower).Order().ToArray();
        var singles = entries.GroupBy(x => x).Where(g => g.Count() == 1).Select(g => g.Key).ToArray();
        var selected = singles.Where(symbol.Upper.Contains).ToHashSet();
        selected.SymmetricExceptWith(singles.Where((_, i) => i % 2 == 1));
        if (selected.Count % 2 != 0) selected.SymmetricExceptWith(singles);
        return new(index, PartitionLabels.Cycles(entries), selected, BigInteger.One << (singles.Length / 2));
    }

    // The source is the full almost-character basis in characteristic two
    // and the initial defect-one columns in odd characteristic.
    // All odd-defect symbols occur on the output axis, including cuspidal rows.
    internal static LaurentPolynomial[][] Transform(Symbol[] symbols, LaurentPolynomial[][] almost)
    {
        var result = new LaurentPolynomial[symbols.Length][];
        foreach (var family in symbols.Select(ParameterOf).GroupBy(p => p.Family))
        {
            var sources = family.Where(p => p.Index < almost.Length).ToArray();
            foreach (var target in family)
            {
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
        }
        return result;
    }
}

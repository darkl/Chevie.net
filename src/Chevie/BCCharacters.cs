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

    // See TsChevie TwistedDSymbols.ts and Chevie.jl weyl2d.jl (Frank Luebeck, 1994–2001).
    /// <summary>Pair the type D almost characters with the symbols of the rational form.</summary>
    internal static (Symbol[] Symbols, LaurentPolynomial[][] Values) TypeDRows(
        SignedBasis principal, SignedCharacters weyl, LaurentPolynomial[][] almost)
    {
        var (symbols, preferred) = TypeDSymbols(principal, weyl);
        return (symbols, Transform(symbols, almost, preferred));
    }

    // Catalogs need the ordered symbols before any character table is built.
    internal static (Symbol[] Symbols, Symbol[]? Preferred) TypeDSymbols(SignedBasis principal, SignedCharacters weyl)
    {
        // Keep the Springer order, including both constituents of a split
        // periodic symbol or the preferred orientation of a twisted extension.
        var defectZero = principal.Characters.Select(parameter =>
        {
            var (upper, lower) = parameter.Pair.SymbolRows(0, step: 1, lowerShift: 0);
            return new Symbol(upper, lower, parameter.Constituent);
        }).ToArray();

        // Defect 2k leaves relative rank n − k². Split characters have even k
        // starting at zero. In the twisted form k is odd, so the defect-zero
        // symbols occur only on the source axis of the Fourier transform.
        var twisted = principal.Kind == SignedBasisKind.TwistedD;
        var characters = new List<Symbol>();
        if (!twisted) characters.AddRange(defectZero);
        for (var k = twisted ? 1 : 2; k * k <= principal.Rank; k += 2)
            foreach (var pair in weyl.Bipartitions(principal.Rank - k * k))
            {
                var (upper, lower) = pair.SymbolRows(2 * k, step: 1, lowerShift: 0);
                characters.Add(new(upper, lower));
            }

        return (characters.ToArray(), twisted ? defectZero : null);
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

    private static Rational FourierWeight(Parameter target, Parameter source)
    {
        var intersection = target.Selected.Count(source.Selected.Contains);
        return new Rational(intersection % 2 == 0 ? 1 : -1, target.Denominator);
    }

    // One classical target against the principal almost characters, in Transform order.
    internal static Rational[] FourierRow(Symbol[] symbols, int index, Symbol[]? preferred = null)
    {
        var target = ParameterOf(symbols[index], index, preferred != null);
        var sourceSymbols = preferred ?? symbols;
        var row = new Rational[sourceSymbols.Length];
        if (preferred == null && target.Denominator.IsOne)
        {
            row[index] = Rational.One;
            return row;
        }
        for (var i = 0; i < sourceSymbols.Length; i++)
        {
            var source = ParameterOf(sourceSymbols[i], i, preferred != null);
            if (target.Family == source.Family) row[i] = FourierWeight(target, source);
        }
        return row;
    }

    // The source contains the contributing almost characters in defect order.
    // On odd-characteristic unipotent classes only the principal series contributes.
    // All symbols occur on the output axis, including cuspidal rows.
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
                var weight = FourierWeight(target, source);
                var terms = almost[source.Index];
                for (var j = 0; j < row.Length; j++)
                    if (!terms[j].IsZero) row[j] += weight * terms[j];
            }
            result[target.Index] = row;
        }
        return result;
    }
}

using System.Numerics;

namespace Chevie;

/// <summary>A single ordered member in the ordinary Spin selector after central descent.</summary>
public sealed class SpinCharacterFamily
{
    /// <summary>Replayable ordinary character ID scoped to the finite image, field branch and native series.</summary>
    public string Id { get; }
    /// <summary>Ordered fixed labels, free returns, frame and constituent marks.</summary>
    public string Label { get; }
    /// <summary>Zero-based row within each source packet.</summary>
    public int Index { get; }
    /// <summary>Constituent or paired spinor mark shared by all eligible frames.</summary>
    public SpinCharacterMark Mark => Sources[0].Members[Index];
    /// <summary>Single spectrum or two complementary faithful frames in positive, negative order.</summary>
    public IReadOnlyList<SpinSpectrum> Sources { get; }
    /// <summary>Action of the covering involution z.</summary>
    public int CoveringSign => Sources[0].CoveringSign;
    /// <summary>Free coordinates and primitive supplies after any quadratic refinement.</summary>
    public SpinOrbitFamily Orbits => Sources[0].Orbits;
    /// <summary>Names k1, k2, … of the dual starts, including quadratically marked starts.</summary>
    public IReadOnlyList<string> Inputs { get; }
    /// <summary>Degree polynomial for one irreducible character.</summary>
    public LaurentPolynomial Degree => Sources[0].Degree;
    /// <summary>Exact number of characters for this member after imposing the kernel conditions.</summary>
    public LaurentPolynomial Multiplicity => Orbits.Multiplicity;

    internal SpinCharacterFamily(FamilyIdentity identity, int position, IReadOnlyList<SpinSpectrum> sources, int index)
    {
        (Sources, Index) = (sources, index);
        Inputs = Array.AsReadOnly(Orbits.Coordinates.Select(c => c.Name).ToArray());
        var parts = new List<string> { Orbits.Label };
        foreach (var source in sources) Describe(source, parts);
        Label = string.Join(' ', parts).Trim();
        Id = identity.Id("character", position, Label, sources[0].Kind.ToString().ToLowerInvariant());
    }

    /// <summary>Counts admissible rows on this branch, returning zero if a primitive pool is too small.</summary>
    public BigInteger Count(BigInteger fieldSize) => Orbits.Count(fieldSize);

    /// <summary>Resolves the unique eligible frame and the selector's ordered diagonal mark at one point.</summary>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³ − 1.</param>
    /// <param name="residues">Canonical starts in input order. Omit for the empty tuple.</param>
    public SpinCharacterRow Representative(BigInteger fieldSize, IReadOnlyList<BigInteger>? residues = null)
    {
        var starts = Orbits.Representative(fieldSize, residues ?? []);
        var selected = Sources.Single(s => s.Accepts(starts.Residues));
        return new(new SpinCharacterPoint(selected, starts, selected.OrderedCocycle), Index);
    }

    // selection/spin/Catalog.ts (MIT, PROVENANCE.md). These strings are part of the native ID.
    private void Describe(SpinSpectrum s, List<string> parts)
    {
        var paired = s.Kind == SpinCharacterKind.Paired;
        if (paired) parts.Add(s.First.Symbol.Label);
        if (s.Exceptional.Count != 0) parts.Add("i[" + PartitionLabels.Cycles(s.Exceptional.ToArray()) + "]");
        if (s.Kind == SpinCharacterKind.Vector)
        {
            Core("+", s.First);
            Core("−", s.Second!);
            parts.Add(s.Orientation == -1 ? "frame odd" : "frame even");
        }
        else
        {
            if (!paired) parts.Add(s.First.Symbol.Label);
            if (s.Orientation is int frame) parts.Add(FormattableString.Invariant($"frame {frame}"));
        }
        if (paired) parts.Add(FormattableString.Invariant($"pair {Mark.Pair} spinor {Mark.Spinor}"));
        else if (Mark.Constituent is int choice) parts.Add(choice == 1 ? "+" : "-");

        void Core(string sign, SpinFixedSymbol symbol)
        {
            if (symbol.Rank == 0) return;
            var form = symbol.WittSign == 1 ? "split" : "nonsplit";
            parts.Add(FormattableString.Invariant($"{sign}{symbol.Rank} {form} #{symbol.CharacterIndex}"));
        }
    }
}

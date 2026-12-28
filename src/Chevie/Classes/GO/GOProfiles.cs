using System.Text.Json;

namespace Chevie;

// GOClassMarks.ts: simultaneous diagonal action, root exchange and both components (MIT).
internal sealed record GOProfileMark(OrthogonalBlockChoice? Positive, OrthogonalBlockChoice? Negative,
    OrthogonalBlockChoice? Exchanged, int? MinusDiscriminant = null);

internal sealed record GOProfile(MultiplierSquareClass Branch, SpPrimary[] Primary,
    OrthogonalBlockChoice? Positive, OrthogonalBlockChoice? Negative, OrthogonalBlockChoice? Exchanged,
    IReadOnlyList<GOProfileMark> Marks, bool Canonical, bool SelfDualFixed)
{
    internal bool Outer => (Positive ?? Exchanged)?.WittSign == null && (Positive ?? Exchanged) != null;
    internal int DeterminantSign => Outer ? -1 : 1;
    internal SOOrientation FirstOrientation => Branch == MultiplierSquareClass.Square &&
        new[] { Positive, Negative }.Any(b => b?.Partition.Any(p => p % 2 != 0) == true)
        ? SOOrientation.Unique : SOOrientation.Even;
}

internal sealed class GOProfiles(int rank, int witt)
{
    private readonly Dictionary<(int Rank, int? Witt), OrthogonalBlockChoice[]> choices = [];
    private readonly Dictionary<OrthogonalBlockChoice, OrthogonalBlockChoice> partners = [];

    private OrthogonalBlockChoice[] Choices(int r, int? form)
    {
        if (!choices.TryGetValue((r, form), out var result))
            choices[(r, form)] = result = OrthogonalBlockChoice.Enumerate(r, form).ToArray();
        return result;
    }

    private OrthogonalBlockChoice? Diagonal(OrthogonalBlockChoice? block)
    {
        if (block == null || block.Identity || block.WittSign == null || block.Labels.Count == 2) return block;
        if (partners.TryGetValue(block, out var saved)) return saved;
        var column = block.Data!.OrthogonalSimilitudeColumn(block.Columns[0]);
        var partner = Choices(block.Rank, block.WittSign).Single(b => b.Columns[0] == column);
        partners[block] = partner;
        partners[partner] = block;
        return partner;
    }

    internal GOProfile Square(SpPrimary[] primary, OrthogonalBlockChoice? plus, OrthogonalBlockChoice? minus)
    {
        var a = Diagonal(plus); var b = Diagonal(minus);
        var candidates = new[] { (plus, minus), (a, b), (minus, plus), (b, a) };
        var keys = candidates.Select(c => Key(c.Item1, c.Item2)).ToArray();
        var index = Array.IndexOf(keys, keys.Min(StringComparer.Ordinal)!);
        var (first, second) = candidates[index];
        var marks = new List<GOProfileMark>();
        if (first != null && first.WittSign == null)
        {
            marks.Add(new(first, second, null, 1));
            marks.Add(new(first, second, null, -1));
        }
        else
        {
            marks.Add(new(first, second, null));
            if (keys[0] != keys[1]) marks.Add(new(candidates[index ^ 1].Item1, candidates[index ^ 1].Item2, null));
        }
        return new(MultiplierSquareClass.Square, primary, first, second, null, marks.AsReadOnly(),
            index == 0, keys[0] == keys[2] || keys[0] == keys[3]);
    }

    internal static GOProfile Nonsquare(SpPrimary[] primary, OrthogonalBlockChoice? block) =>
        new(MultiplierSquareClass.Nonsquare, primary, null, null, block,
            Array.AsReadOnly(new[] { new GOProfileMark(null, null, block) }), true, true);

    internal IEnumerable<GOProfile> Enumerate(int? determinantSign = null)
    {
        if (determinantSign != -1)
        {
            foreach (var p in SquareProfiles(rank, false)) yield return p;
        }
        if (determinantSign != 1)
            foreach (var p in SquareProfiles(rank - 1, true)) yield return p;
        for (var dimension = 0; dimension <= rank; dimension++)
        {
            var even = dimension % 2 == 0;
            if (even && determinantSign == -1 || !even && determinantSign == 1) continue;
            foreach (var primary in PrimaryProfiles.Enumerate(rank - dimension, true, static (d, s, p) => new SpPrimary(d, s, p)))
            {
                var form = even ? ReciprocalSupply.ProfileWittSign(primary, witt) : (int?)null;
                if (dimension == 0)
                {
                    if (form == 1) yield return Nonsquare(primary, null);
                }
                else foreach (var block in Choices(dimension / 2, form)) yield return Nonsquare(primary, block);
            }
        }
    }

    private IEnumerable<GOProfile> SquareProfiles(int remaining, bool odd)
    {
        for (var i = 0; i <= remaining; i++)
        foreach (var plus in Blocks(i))
        for (var j = 0; j <= remaining - i; j++)
        foreach (var minus in Blocks(j))
        foreach (var primary in PrimaryProfiles.Enumerate(remaining - i - j, true, static (d, s, p) => new SpPrimary(d, s, p)))
        {
            if (!odd && ReciprocalSupply.ProfileWittSign(primary, (plus?.WittSign ?? 1) * (minus?.WittSign ?? 1)) != witt) continue;
            var selection = Square(primary, plus, minus);
            if (selection.Canonical) yield return selection;
        }

        IEnumerable<OrthogonalBlockChoice?> Blocks(int r) => odd ? Choices(r, null).Cast<OrthogonalBlockChoice?>() :
            r == 0 ? new OrthogonalBlockChoice?[] { null } : Choices(r, 1).Concat(Choices(r, -1)).Cast<OrthogonalBlockChoice?>();
    }

    // Counts at one fixed multiplier use the full GO scalar stabilizer,
    // including when scalar negation exchanges two separately marked GSO frames.
    internal static LaurentPolynomial FixedMultiplierCount(GOProfile profile, ReciprocalSupply supply,
        Func<int, int, LaurentPolynomial> orbitCount, int fullScalarOrder, int residue) =>
        TraceNegationCounts.Projective(profile.Primary, supply.Multiplicity.Value, orbitCount,
            profile.Branch, profile.SelfDualFixed, fullScalarOrder, residue) * new Rational(2, fullScalarOrder);

    internal static LaurentPolynomial Centralizer(GOProfile profile)
    {
        var order = OrthogonalBlockChoice.FixedCentralizer([], profile.Primary);
        foreach (var block in new[] { profile.Positive, profile.Negative, profile.Exchanged }.OfType<OrthogonalBlockChoice>())
        {
            var factor = block.Centralizer.Value;
            if (profile.Branch == MultiplierSquareClass.Nonsquare) factor = factor.Substitute(LaurentPolynomial.Variable.Pow(2));
            if (block.Partition.Any(p => p % 2 != 0)) factor *= 2;
            order *= factor;
        }
        return order * (LaurentPolynomial.Variable - 1) * new Rational(1, profile.Marks.Count);
    }

    private static string Key(OrthogonalBlockChoice? plus, OrthogonalBlockChoice? minus) =>
        JsonSerializer.Serialize(new[] { Block(plus), Block(minus) });

    private static object?[] Block(OrthogonalBlockChoice? b) => b == null ? [1] :
        [0, b.Rank, b.WittSign == null ? null : b.WittSign == 1 ? "split" : "nonsplit", b.Labels[0]];
}

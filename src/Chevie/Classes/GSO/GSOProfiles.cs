using System.Text.Json;

namespace Chevie;

// GOClassMarks.ts: one diagonal action on both rational fixed-space labels (MIT).
internal sealed record GSOProfile(MultiplierSquareClass Branch, SpPrimary[] Primary,
    OrthogonalBlockChoice? Positive, OrthogonalBlockChoice? Negative, OrthogonalBlockChoice? Exchanged,
    IReadOnlyList<GSORationalMark> Marks, bool Canonical, bool SelfDualFixed)
{
    internal SOOrientation FirstOrientation => Branch == MultiplierSquareClass.Square &&
        new[] { Positive, Negative }.Any(b => b?.Partition.Any(p => p % 2 != 0) == true)
        ? SOOrientation.Unique : SOOrientation.Even;
}

internal sealed class GSOProfiles(int rank, int witt)
{
    private readonly Dictionary<(int Rank, int Witt), OrthogonalBlockChoice[]> choices = [];
    private readonly Dictionary<OrthogonalBlockChoice, OrthogonalBlockChoice> partners = [];

    private OrthogonalBlockChoice[] Choices(int r, int form)
    {
        if (!choices.TryGetValue((r, form), out var result))
            choices[(r, form)] = result = OrthogonalBlockChoice.Enumerate(r, form).ToArray();
        return result;
    }

    private OrthogonalBlockChoice? Diagonal(OrthogonalBlockChoice? block)
    {
        if (block == null || block.Identity || block.Labels.Count == 2) return block;
        if (partners.TryGetValue(block, out var saved)) return saved;
        var column = block.Data!.OrthogonalSimilitudeColumn(block.Columns[0]);
        var partner = Choices(block.Rank, block.WittSign!.Value).Single(b => b.Columns[0] == column);
        partners[block] = partner;
        partners[partner] = block;
        return partner;
    }

    internal GSOProfile Square(SpPrimary[] primary, OrthogonalBlockChoice? plus, OrthogonalBlockChoice? minus)
    {
        var a = Diagonal(plus); var b = Diagonal(minus);
        var candidates = new[] { (plus, minus), (a, b), (minus, plus), (b, a) };
        var keys = candidates.Select(c => Key(c.Item1, c.Item2)).ToArray();
        var index = Array.IndexOf(keys, keys.Min(StringComparer.Ordinal)!);
        var (first, second) = candidates[index];
        var marks = new List<GSORationalMark> { Mark(first, second) };
        if (keys[0] != keys[1]) marks.Add(Mark(candidates[index ^ 1].Item1, candidates[index ^ 1].Item2));
        return new(MultiplierSquareClass.Square, primary, first, second, null, marks.AsReadOnly(),
            index == 0, keys[0] == keys[2] || keys[0] == keys[3]);

        static GSORationalMark Mark(OrthogonalBlockChoice? p, OrthogonalBlockChoice? m) =>
            new(p == null ? null : new(p), m == null ? null : new(m), null);
    }

    internal static GSOProfile Nonsquare(SpPrimary[] primary, OrthogonalBlockChoice? block) =>
        new(MultiplierSquareClass.Nonsquare, primary, null, null, block,
            Array.AsReadOnly(new[] { new GSORationalMark(null, null, block == null ? null : new(block)) }), true, true);

    internal IEnumerable<GSOProfile> Enumerate()
    {
        for (var i = 0; i <= rank; i++)
            foreach (var plus in Blocks(i))
                for (var j = 0; j <= rank - i; j++)
                    foreach (var minus in Blocks(j))
                        foreach (var primary in PrimaryProfiles.Enumerate(rank - i - j, true, static (d, s, p) => new SpPrimary(d, s, p)))
                        {
                            if (ReciprocalSupply.ProfileWittSign(primary, (plus?.WittSign ?? 1) * (minus?.WittSign ?? 1)) != witt) continue;
                            var selection = Square(primary, plus, minus);
                            if (selection.Canonical) yield return selection;
                        }
        for (var dimension = 0; dimension <= rank; dimension += 2)
            foreach (var primary in PrimaryProfiles.Enumerate(rank - dimension, true, static (d, s, p) => new SpPrimary(d, s, p)))
            {
                var form = ReciprocalSupply.ProfileWittSign(primary, witt);
                if (dimension == 0)
                {
                    if (form == 1) yield return Nonsquare(primary, null);
                }
                else foreach (var block in Choices(dimension / 2, form)) yield return Nonsquare(primary, block);
            }

        IEnumerable<OrthogonalBlockChoice?> Blocks(int r) => r == 0 ? new OrthogonalBlockChoice?[] { null } :
            Choices(r, 1).Concat(Choices(r, -1)).Cast<OrthogonalBlockChoice?>();
    }

    private static string Key(OrthogonalBlockChoice? plus, OrthogonalBlockChoice? minus) =>
        JsonSerializer.Serialize(new[] { Block(plus), Block(minus) });

    private static object[] Block(OrthogonalBlockChoice? b) => b == null ? [1] :
        [0, b.Rank, b.WittSign == 1 ? "split" : "nonsplit", b.Labels[0]];
}

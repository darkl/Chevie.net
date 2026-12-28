namespace Chevie;

// The proper component projects the common GO class-mark engine without fusing its SO frames.
internal sealed record GSOProfile(GOProfile Full)
{
    internal MultiplierSquareClass Branch => Full.Branch;
    internal SpPrimary[] Primary => Full.Primary;
    internal OrthogonalBlockChoice? Positive => Full.Positive;
    internal OrthogonalBlockChoice? Negative => Full.Negative;
    internal OrthogonalBlockChoice? Exchanged => Full.Exchanged;
    internal bool Canonical => Full.Canonical;
    internal bool SelfDualFixed => Full.SelfDualFixed;
    internal SOOrientation FirstOrientation => Full.FirstOrientation;
    internal IReadOnlyList<GSORationalMark> Marks { get; } = Array.AsReadOnly(Full.Marks.Select(m =>
        new GSORationalMark(m.Positive == null ? null : new(m.Positive),
            m.Negative == null ? null : new(m.Negative), m.Exchanged == null ? null : new(m.Exchanged))).ToArray());
}

internal sealed class GSOProfiles(int rank, int witt)
{
    private readonly GOProfiles profiles = new(rank, witt);
    internal GSOProfile Square(SpPrimary[] primary, OrthogonalBlockChoice? plus, OrthogonalBlockChoice? minus) =>
        new(profiles.Square(primary, plus, minus));
    internal static GSOProfile Nonsquare(SpPrimary[] primary, OrthogonalBlockChoice? block) =>
        new(GOProfiles.Nonsquare(primary, block));
    internal IEnumerable<GSOProfile> Enumerate() => profiles.Enumerate(1).Select(p => new GSOProfile(p));
}

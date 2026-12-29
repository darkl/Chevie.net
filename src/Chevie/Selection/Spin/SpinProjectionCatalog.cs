namespace Chevie;

/// <summary>Signed SO vector projections for odd-field Spin and general spin parameters.</summary>
/// <remarks>With no prescribed norm, the catalog keeps the reference projections for Spin
/// in the native central comparison order. An explicit norm keeps all proper SO classes
/// with that spinor norm. Neither choice fuses lifts in distinct fibers.</remarks>
public sealed class SpinProjectionCatalog
{
    private readonly FamilyStream<SpinProjectionFamily> families;
    private readonly string prefix;
    internal SpinField Field { get; }

    /// <summary>Vector dimension, at least three.</summary>
    public int Dimension { get; }
    /// <summary>Field size modulo eight.</summary>
    public int QMod8 => Field.QMod8;
    /// <summary>+1 for split or odd dimension, −1 for nonsplit even dimension.</summary>
    public int WittSign { get; }
    /// <summary>Requested SO spinor norm ±1, or null for canonical Spin reference projections.</summary>
    public int? SpinorNorm { get; }
    /// <summary>Determinant square class of the reference quadratic space.</summary>
    public int DeterminantSign => Dimension % 2 == 0 ? WittSign * Field.MinusPower(Dimension / 2) : 1;
    /// <summary>Whether a rational volume element projects to −I and can compare opposite classes.</summary>
    public bool HasRationalVolume => SpinCenter.HasVolumes(Dimension, DeterminantSign);

    /// <summary>Opens a lazy stream of vector profiles with marked Cayley factors.</summary>
    /// <param name="dimension">Dimension of the vector representation, at least three.</param>
    /// <param name="qMod8">Odd residue 1, 3, 5 or 7.</param>
    /// <param name="wittSign">+1 for split or odd dimension, −1 for nonsplit even dimension.</param>
    /// <param name="spinorNorm">Leave unset for Spin reference projections. Use +1 for all SO classes
    /// inside Ω or −1 for those outside Ω, preserving both ends of a proper orbit.</param>
    public SpinProjectionCatalog(int dimension, int qMod8, int wittSign = 1, int? spinorNorm = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 3);
        if (wittSign is not (1 or -1) || (dimension % 2 != 0 && wittSign != 1))
            throw new ArgumentOutOfRangeException(nameof(wittSign));
        if (spinorNorm is not (null or 1 or -1)) throw new ArgumentOutOfRangeException(nameof(spinorNorm));
        Field = new(qMod8);
        (Dimension, WittSign, SpinorNorm) = (dimension, wittSign, spinorNorm);
        var scope = spinorNorm switch { null => "spin", 1 => "square", _ => "nonsquare" };
        prefix = FormattableString.Invariant($"spin-projections/v1/{dimension}/{wittSign}/{qMod8}/{scope}/");
        families = new(SpinProjectionLabels.Enumerate(this).Select((p, i) =>
            new SpinProjectionFamily(prefix, i, p.Orbits, p.Projection, p.Parameters, p.Reversal)));
    }

    /// <summary>Projection profiles in native order, including those empty at a particular field.</summary>
    public IEnumerable<SpinProjectionFamily> Families => families.Replay();

    /// <summary>Reads a page in projection order with a zero-based offset and a positive limit.</summary>
    public OrdinaryPage<SpinProjectionFamily> Page(int offset = 0, int limit = 32) =>
        families.Page(offset, limit, static f => f);

    /// <summary>Resolves a projection ID within the same dimension, form, field branch and norm scope.</summary>
    public SpinProjectionFamily Family(string id) => families.Lookup(id, prefix, static f => f.Id);
}

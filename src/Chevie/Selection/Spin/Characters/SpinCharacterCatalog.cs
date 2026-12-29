using System.Numerics;

namespace Chevie;

/// <summary>Ordinary character spectra of Spin, Ω, PΩ and the two finite half-spin images over odd fields.</summary>
/// <remarks>Use <see cref="Families"/> for selector order and exact counts after descent.
/// <see cref="Rows"/> instead follows the spectrum, canonical tuple and packet member order.
/// Half-spin targets describe images of rational Spin points before adjoining diagonal cosets.</remarks>
public sealed partial class SpinCharacterCatalog
{
    private readonly FamilyStream<SpinSpectrum> spectra;
    private readonly FamilyStream<SpinCharacterFamily> families;

    /// <summary>Class catalog for the same space, residue and central kernel.</summary>
    public SpinClassCatalog Classes { get; }
    /// <summary>Vector dimension, at least three.</summary>
    public int Dimension => Classes.Dimension;
    /// <summary>Required field size modulo eight.</summary>
    public int QMod8 => Classes.QMod8;
    /// <summary>+1 for split or odd dimension, −1 for nonsplit even dimension.</summary>
    public int WittSign => Classes.WittSign;
    /// <summary>Selected central image of rational Spin points.</summary>
    public SpinImage Image => Classes.Image;
    /// <summary>Order of the selected finite group.</summary>
    public LaurentPolynomial GroupOrder => Classes.GroupOrder;
    internal LaurentPolynomial SpinOrder { get; }
    internal SpinField Field => Classes.Field;
    internal SpinCenter Center => Classes.Center;

    /// <summary>Opens a lazy spectrum and ordinary selector for a single field branch.</summary>
    /// <param name="dimension">Vector dimension, at least three.</param>
    /// <param name="qMod8">Odd residue 1, 3, 5 or 7.</param>
    /// <param name="wittSign">+1 for split or odd dimension, −1 for nonsplit even dimension.</param>
    /// <param name="image">The two finite half-spin images require split dimension divisible by four, at least eight.</param>
    public SpinCharacterCatalog(int dimension, int qMod8, int wittSign = 1, SpinImage image = SpinImage.Spin)
    {
        Classes = new(dimension, qMod8, wittSign, image);
        SpinOrder = Classes.GroupOrder * Classes.Kernel.Count;
        spectra = new(new SpinSpectra(this).Enumerate());
        families = new(Enumerate());
    }

    /// <summary>Normalized spectra with any remaining central congruence on the unrefined starts.</summary>
    public IEnumerable<SpinSpectrum> Spectra => spectra.Replay();

    /// <summary>One entry per ordered member, with exact counts after any quadratic refinement or frame selection.</summary>
    public IEnumerable<SpinCharacterFamily> Families => families.Replay();

    /// <summary>Reads a page of the ordinary selector with a zero-based offset and a positive limit.</summary>
    public OrdinaryPage<SpinCharacterFamily> Page(int offset = 0, int limit = 32) =>
        families.Page(offset, limit, static f => f);

    /// <summary>Resolves a native ordinary character ID within this group and residue branch.</summary>
    public SpinCharacterFamily Family(string id) =>
        families.Lookup(id, Classes.Identity.Prefix("character"), static f => f.Id);

    /// <summary>Enumerates actual rows in spectrum order, preserving unmarked diagonal actions.</summary>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³ − 1.</param>
    public IEnumerable<SpinCharacterRow> Rows(BigInteger fieldSize)
    {
        Field.Check(fieldSize, native: true);
        foreach (var source in Spectra)
        foreach (var starts in source.Orbits.Representatives(fieldSize))
        {
            if (!source.Accepts(starts.Residues)) continue;
            foreach (var row in new SpinCharacterPoint(source, starts, null).Rows()) yield return row;
        }
    }

    private IEnumerable<SpinCharacterFamily> Enumerate()
    {
        var position = 0;
        foreach (var sources in Packets())
            for (var i = 0; i < sources[0].RowCount; i++)
                yield return new(Classes.Identity, position++, sources, i);
    }

    // Selection.ts (MIT, PROVENANCE.md). A vector congruence is constant on
    // each quadratic pool. For a variable faithful congruence the opposite
    // frame selects the complementary tuples, so count the starts only once.
    private IEnumerable<IReadOnlyList<SpinSpectrum>> Packets()
    {
        var marked = new Dictionary<SpinOrbitFamily, SpinOrbitCatalog>();
        using var stream = Spectra.GetEnumerator();
        while (stream.MoveNext())
        {
            var s = stream.Current;
            if (Image is SpinImage.Spin or SpinImage.Omega || s.Kind != SpinCharacterKind.Vector && s.Eligibility == null)
                yield return Array.AsReadOnly(new[] { s });
            else if (s.Kind == SpinCharacterKind.Vector)
            {
                if (!marked.TryGetValue(s.Orbits, out var profiles))
                    marked[s.Orbits] = profiles = SpinOrbitCatalog.Refine(s.Orbits);
                foreach (var refined in s.Refine(profiles)) yield return Array.AsReadOnly(new[] { refined });
            }
            else
            {
                if (!stream.MoveNext() || !s.IsOppositeFrame(stream.Current))
                    throw new InvalidOperationException("Expected complementary volume frames.");
                yield return Array.AsReadOnly(new[] { s, stream.Current });
            }
        }
    }
}

namespace Chevie;

/// <summary>Action of vector negation on a proper SO class.</summary>
public enum SpinNegationKind
{
    /// <summary>Neither volume is rational.</summary>
    NoVolume,
    /// <summary>The two frames represent different SO classes.</summary>
    Distinct,
    /// <summary>The projections are conjugate in SO.</summary>
    Fixed
}

/// <summary>Fusion of Spin classes under one rational central kernel.</summary>
public sealed class SpinQuotientFusion
{
    private readonly Lazy<LaurentPolynomial> order;

    /// <summary>Finite image in which the centralizer is measured.</summary>
    public SpinImage Image { get; }
    /// <summary>Half-spin weight-lattice index η, absent on the other images.</summary>
    public int? Quotient { get; }
    /// <summary>Index ρ of the volume killed by the half-spin map.</summary>
    public int? VolumeIndex { get; }
    /// <summary>Elements killed by the image map, in central order.</summary>
    public IReadOnlyList<SpinCentralElement> Kernel { get; }
    /// <summary>Kernel elements preserving each Spin class in this branch.</summary>
    public IReadOnlyList<SpinCentralElement> Stabilizer { get; }
    /// <summary>One ordered set of zero-based Spin class indices per image class.</summary>
    public IReadOnlyList<IReadOnlyList<int>> Orbits { get; }
    /// <summary>Common order of the centralizer in this finite image.</summary>
    public LaurentPolynomial CentralizerOrder => order.Value;

    internal SpinQuotientFusion(SpinFusionBranch branch, SpinImage image)
    {
        var fusion = branch.Fusion;
        var center = fusion.Center;
        Image = image;
        Quotient = center.Quotient(image);
        VolumeIndex = center.VolumeIndex(image);
        Kernel = center.Kernel(image);
        var classes = branch.SpinClasses;
        int Act(int i, SpinCentralElement z) => branch.ClassIndex(fusion.Translate(classes[i], z));
        Stabilizer = Array.AsReadOnly(Kernel.Where(z => Act(0, z) == 0).ToArray());

        var seen = new bool[classes.Count];
        var orbits = new List<IReadOnlyList<int>>();
        for (var i = 0; i < classes.Count; i++)
        {
            if (seen[i]) continue;
            var orbit = Kernel.Select(z => Act(i, z)).Distinct().Order().ToArray();
            foreach (var j in orbit) seen[j] = true;
            orbits.Add(Array.AsReadOnly(orbit));
        }
        Orbits = orbits.AsReadOnly();
        order = new(() => fusion.Fiber.CentralizerOrder * new Rational(Stabilizer.Count, Kernel.Count));
    }
}

/// <summary>Ordered Spin classes and their finite images for one proper negation branch.</summary>
public sealed class SpinFusionBranch
{
    private readonly int correction = 1;
    private readonly Lazy<SpinQuotientFusion> spin, omega, projective;
    private readonly Lazy<IReadOnlyList<SpinQuotientFusion>> half;

    /// <summary>Underlying family of marked vector projections.</summary>
    public SpinClassFusion Fusion { get; }
    /// <summary>Whether the rational volume fixes or exchanges proper projections.</summary>
    public SpinNegationKind Kind { get; }
    /// <summary>Allowed total reversal counts modulo four for a fixed branch.</summary>
    public IReadOnlyList<int> ReversalResidues { get; }
    /// <summary>Representatives in fiber order, with the opposite fiber appended when distinct.</summary>
    public IReadOnlyList<SpinFusionMarks> SpinClasses { get; }
    /// <summary>Each Spin class individually.</summary>
    public SpinQuotientFusion Spin => spin.Value;
    /// <summary>Vector image in SO.</summary>
    public SpinQuotientFusion Omega => omega.Value;
    /// <summary>Projective image of the spinor kernel.</summary>
    public SpinQuotientFusion ProjectiveOmega => projective.Value;
    /// <summary>Finite half-spin images in lattice order, empty when unavailable.</summary>
    public IReadOnlyList<SpinQuotientFusion> HalfSpin => half.Value;

    // SpinClassFusion.ts (MIT, PROVENANCE.md). In a proper matched frame
    // the signed Weyl comparison has exponent (n + R)/2 plus the end bit.
    internal SpinFusionBranch(SpinClassFusion fusion, SpinNegationKind kind, params int[] residues)
    {
        (Fusion, Kind, ReversalResidues) = (fusion, kind, Array.AsReadOnly(residues));
        var v = fusion.Projection;
        if (kind == SpinNegationKind.Fixed && v.Orientation != SOOrientation.Unique)
        {
            var exponent = v.Dimension / 4 + residues[0] / 2 + (v.Orientation == SOOrientation.Odd ? 1 : 0);
            correction = exponent % 2 == 0 ? 1 : -1;
        }
        var classes = new List<SpinFusionMarks>();
        for (var side = 0; side <= (kind == SpinNegationKind.Distinct ? 1 : 0); side++)
        foreach (var m in fusion.Fiber.Representatives)
            classes.Add(new(side, m.Spinor, m.Lift));
        SpinClasses = classes.AsReadOnly();
        spin = new(() => new(this, SpinImage.Spin));
        omega = new(() => new(this, SpinImage.Omega));
        projective = new(() => new(this, SpinImage.ProjectiveOmega));
        half = new(() => fusion.Center.HalfSpin ? Array.AsReadOnly(new SpinQuotientFusion[] {
            new(this, SpinImage.HalfSpinImage0), new(this, SpinImage.HalfSpinImage1) }) : []);
    }

    /// <summary>Returns the kernel action for a finite image available on this branch.</summary>
    public SpinQuotientFusion Quotient(SpinImage image) => image switch
    {
        SpinImage.Spin => Spin,
        SpinImage.Omega => Omega,
        SpinImage.ProjectiveOmega => ProjectiveOmega,
        _ => HalfSpin[Fusion.Center.Quotient(image)!.Value]
    };

    /// <summary>Locates a class in either frame using zero-based indices in <see cref="SpinClasses"/>.</summary>
    /// <exception cref="ArgumentException">The marks are invalid or lie outside the rational Spin image.</exception>
    public int ClassIndex(SpinFusionMarks marks)
    {
        Fusion.Center.Validate(marks);
        if (marks.Obstruction is { Volume: 1 })
            throw new ArgumentException("The nonlifting coset is outside the rational Spin image.", nameof(marks));
        var fiber = Fusion.Fiber;
        if (marks.Side == 0) return fiber.ClassIndex(marks.Signs);
        if (Kind == SpinNegationKind.Distinct) return fiber.Representatives.Count + fiber.ClassIndex(marks.Signs);
        var change = Fusion.Comparison;
        return fiber.ClassIndex(new(marks.Spinor * change.Spinor, marks.Lift * change.Lift * correction));
    }
}

namespace Chevie;

/// <summary>Relative marks of a rational Spin lift above one proper vector class.</summary>
public readonly record struct SpinClassMarks
{
    /// <summary>Spinor norm ±1 of the transporter in SO.</summary>
    public int Spinor { get; }
    /// <summary>Sign of the lift relative to the reference, with −1 the covering involution.</summary>
    public int Lift { get; }

    /// <summary>Pairs a transporter sign and a covering sign, each +1 or −1.</summary>
    public SpinClassMarks(int spinor, int lift)
    {
        if (spinor is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(spinor));
        if (lift is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(lift));
        (Spinor, Lift) = (spinor, lift);
    }
}

/// <summary>Spin conjugacy classes above a single rational SO class contained in Ω.</summary>
/// <remarks>The two covering points need not define two conjugacy classes.
/// A transporter of nonsquare spinor norm can also distinguish Ω classes.
/// This fiber precedes central translations that change the vector projection.</remarks>
public sealed class SpinClassFiber
{
    private static readonly SpinClassMarks[] Marks = [new(1, 1), new(1, -1), new(-1, 1), new(-1, -1)];
    private readonly int[] positions = new int[4];

    /// <summary>Proper vector class with square spinor norm.</summary>
    public SpinVectorClass Projection { get; }
    /// <summary>All simultaneous sign changes preserving the reference Spin class.</summary>
    public IReadOnlyList<SpinClassMarks> Stabilizer { get; }
    /// <summary>First mark in each coset, ordered by transporter and then by lift, positive first.</summary>
    public IReadOnlyList<SpinClassMarks> Representatives { get; }
    /// <summary>Number of classes under conjugacy in Ω, the rational image of Spin.</summary>
    public int OmegaClassCount { get; }
    /// <summary>Factor multiplying the SO centralizer order to give the Spin centralizer order.</summary>
    public Rational CentralizerRatio { get; }
    /// <summary>Common centralizer order in Spin for the classes in this fiber.</summary>
    public LaurentPolynomial CentralizerOrder => Projection.CentralizerOrder * CentralizerRatio;

    // SpinClassFibre.ts (MIT, see PROVENANCE.md). Intersect the kernels
    // of the trivial restrictions of η, η·det₋ and det₋ on the centralizer.
    internal SpinClassFiber(SpinVectorClass projection)
    {
        Projection = projection;
        var vector = Supported(projection, 1);
        var faithful = Supported(projection, -1);
        var reverses = projection.Positive is { Signs.Count: > 0 } && projection.Negative is { Signs.Count: > 0 };
        var stabilizer = Marks.Where(m => (!vector || m.Spinor == 1) && (!faithful || m.Spinor == m.Lift)
            && (reverses || m.Lift == 1)).ToArray();
        Stabilizer = Array.AsReadOnly(stabilizer);
        CentralizerRatio = new Rational(2, stabilizer.Length);
        OmegaClassCount = stabilizer.Any(m => m.Spinor == -1) ? 1 : 2;
        var representatives = new List<SpinClassMarks>();
        foreach (var mark in Marks)
        {
            var index = representatives.FindIndex(r => stabilizer.Contains(new(r.Spinor * mark.Spinor, r.Lift * mark.Lift)));
            if (index < 0)
            {
                index = representatives.Count;
                representatives.Add(mark);
            }
            positions[Position(mark)] = index;
        }
        Representatives = representatives.AsReadOnly();
    }

    /// <summary>Returns the zero-based class index for the supplied transporter and lift signs.</summary>
    /// <exception cref="ArgumentOutOfRangeException">Either sign is outside {+1, −1}.</exception>
    public int ClassIndex(SpinClassMarks marks) => positions[Position(marks)];

    private static int Position(SpinClassMarks marks)
    {
        if (marks.Spinor is not (1 or -1) || marks.Lift is not (1 or -1))
            throw new ArgumentOutOfRangeException(nameof(marks), "Both marks must be +1 or −1.");
        return (marks.Spinor == 1 ? 0 : 2) + (marks.Lift == 1 ? 0 : 1);
    }

    private static bool Supported(SpinVectorClass projection, int omega)
    {
        int? line = null;
        foreach (var primary in projection.Primary)
        {
            if (primary is SpinFixedPrimary block)
            {
                if (block.RepeatedOddLength) return false;
                foreach (var sign in block.Signs)
                {
                    var value = block.Eigenvalue == 1 ? sign : sign * omega;
                    line ??= value;
                    if (value != line) return false;
                }
            }
            else if (primary.Partition.Any(n => n % 2 != 0)) return false;
        }
        return true;
    }
}

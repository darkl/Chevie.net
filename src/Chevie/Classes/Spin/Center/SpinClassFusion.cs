using System.Numerics;
using static Chevie.TypeAClassPhases;

namespace Chevie;

/// <summary>Specialization of central fusion at exact eigenvalue turns in a fixed odd field.</summary>
public sealed class SpinFusionPoint
{
    /// <summary>Marked vector class over g.</summary>
    public SpinVectorRepresentative Reference { get; }
    /// <summary>Class over −g when the volume is rational, retaining the chosen sides of reciprocal pairs.</summary>
    public SpinVectorRepresentative? Opposite { get; }
    /// <summary>V₀ lift sign in the opposite reduced half-determinant section, when available.</summary>
    public int? OppositeLiftSign { get; }
    /// <summary>Selected fusion branch with its symbolic order polynomials.</summary>
    public SpinFusionBranch Branch { get; }

    internal SpinFusionPoint(SpinVectorRepresentative reference, SpinVectorRepresentative? opposite,
        int? sign, SpinFusionBranch branch) =>
        (Reference, Opposite, OppositeLiftSign, Branch) = (reference, opposite, sign, branch);
}

/// <summary>Central action on the Spin classes over one proper SO projection and its rational translates.</summary>
/// <remarks>The reference projection must lie in Ω. Branches give predicates on primitive
/// disjoint orbits, and can have empty supply at a particular field size.</remarks>
public sealed class SpinClassFusion
{
    internal SpinCenter Center { get; }
    /// <summary>Signs of V₀x in the chosen opposite reference, both +1 by default.</summary>
    public SpinClassMarks Comparison { get; }
    /// <summary>Vector frame and actual Cayley determinants on the first side.</summary>
    public SpinVectorClass Projection { get; }
    /// <summary>Signed vector data over −g when −I belongs to Ω.</summary>
    public SpinVectorClass? Opposite { get; }
    /// <summary>Symbolic V₀ conversion for reduced turns, available precisely with the opposite frame.</summary>
    public SpinOppositeLift? OppositeLift { get; }
    /// <summary>Spin classes over the reference projection before translating by the volumes.</summary>
    public SpinClassFiber Fiber { get; }
    /// <summary>Parameter name and negation flag in free primary order.</summary>
    public IReadOnlyList<(string Name, bool Negated)> FreeParameters { get; }
    /// <summary>Alternative tests for −αᵢ, one row per free primary when the volumes are rational.</summary>
    public IReadOnlyList<IReadOnlyList<SpinNegationTest>> Matches { get; }
    /// <summary>Fixed alternatives in reversal order followed by the distinct branch when needed.</summary>
    public IReadOnlyList<SpinFusionBranch> Branches { get; }

    /// <summary>Constructs the rational central action and exact stabilizers for the available images.</summary>
    /// <param name="projection">Proper signed vector class of square spinor norm.</param>
    /// <param name="comparison">Signs of V₀x relative to an independently chosen opposite reference.
    /// Omit to use V₀x as that reference. Requires rational volumes when supplied.</param>
    /// <param name="freeParameters">Optional signed variable per free primary. Names default to x1, x2 and so on.
    /// An opposite pair may share a name with opposite negation flags.</param>
    public SpinClassFusion(SpinVectorClass projection, SpinClassMarks? comparison = null,
        IReadOnlyList<(string Name, bool Negated)>? freeParameters = null)
    {
        ArgumentNullException.ThrowIfNull(projection);
        Projection = projection;
        Fiber = projection.LiftFiber();
        Center = new(projection.Dimension, SpinCenter.HasVolumes(projection.Dimension, projection.DeterminantSign));
        if (!Center.Volumes && comparison.HasValue)
            throw new ArgumentException("A second reference requires a rational volume.", nameof(comparison));
        Comparison = comparison ?? new SpinClassMarks(1, 1);
        if (Comparison.Spinor == 0 || Comparison.Lift == 0) throw new ArgumentOutOfRangeException(nameof(comparison));
        var free = projection.Primary.OfType<SpinFreePrimary>().ToArray();
        var parameters = freeParameters?.ToArray() ?? free.Select((_, i) =>
            (Name: OrdinaryCharacterSelector.Name('x', i), Negated: false)).ToArray();
        CheckParameters(free, parameters, projection.Field);
        FreeParameters = Array.AsReadOnly(parameters);
        if (Center.Volumes)
        {
            Opposite = new SpinVectorClass(projection.QMod8,
                projection.Primary.Select(OppositePrimary).ToArray(), projection.Orientation);
            OppositeLift = new(this, free);
            Matches = SpinNegation.Tests(this, free);
        }
        else Matches = [];
        Branches = SpinNegation.Branches(this, free);
    }

    private static void CheckParameters(SpinFreePrimary[] free, (string Name, bool Negated)[] parameters, SpinField field)
    {
        if (parameters.Length != free.Length)
            throw new ArgumentException("Supply one parameter per free primary.", nameof(parameters));
        var names = new Dictionary<string, int>(StringComparer.Ordinal);
        var seen = new HashSet<(string, bool)>();
        for (var i = 0; i < parameters.Length; i++)
        {
            var p = parameters[i];
            if (string.IsNullOrWhiteSpace(p.Name) || !seen.Add(p))
                throw new ArgumentException("Use a distinct nonempty signed start for each primary.", nameof(parameters));
            if (names.TryAdd(p.Name, i)) continue;
            var other = free[names[p.Name]];
            if (free[i].Block.Degree != other.Block.Degree || free[i].Block.Sign != other.Block.Sign ||
                free[i].QuadraticSign != other.OppositeSign(field))
                throw new ArgumentException("Opposite starts must have compatible returns and quadratic signs.", nameof(parameters));
        }
    }

    private SpinVectorPrimary OppositePrimary(SpinVectorPrimary b)
    {
        if (b is SpinFixedPrimary f)
            return new SpinFixedPrimary(-f.Eigenvalue, f.Partition.ToArray(), f.Signs.ToArray());
        var a = (SpinFreePrimary)b;
        return new SpinFreePrimary(a.Block.Degree, a.Block.Sign, a.OppositeSign(Projection.Field), a.Partition.ToArray());
    }

    /// <summary>Translates marked lifts by a rational central element, preserving both obstruction bits.</summary>
    public SpinFusionMarks Translate(SpinFusionMarks marks, SpinCentralElement element)
    {
        Center.Validate(marks);
        if (element == SpinCentralElement.Identity) return marks;
        if (element == SpinCentralElement.Z)
            return new(marks.Side, marks.Spinor, -marks.Lift, marks.Obstruction);
        if (element is not (SpinCentralElement.V0 or SpinCentralElement.V1))
            throw new ArgumentOutOfRangeException(nameof(element));
        if (!Center.Volumes) throw new ArgumentException("Neither volume is rational on this branch.", nameof(element));
        var sign = marks.Side == 0 ? 1 : Center.ReturnSign;
        if (element == SpinCentralElement.V1) sign = -sign;
        return new(1 - marks.Side, marks.Spinor * Comparison.Spinor, sign * marks.Lift * Comparison.Lift, marks.Obstruction);
    }

    /// <summary>Checks the field, signed primitive orbits and quadratic characters before selecting a branch.</summary>
    /// <param name="fieldSize">Odd prime power on the same residue branch, characteristic at most 2⁵³ − 1.</param>
    /// <param name="eigenvalues">Exact turns for the named starts before applying their negation flags.</param>
    public SpinFusionPoint Specialize(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues)
    {
        ArgumentNullException.ThrowIfNull(eigenvalues);
        var values = new Dictionary<string, Rational>(eigenvalues, StringComparer.Ordinal);
        var phases = FreeParameters.Select(p => values.TryGetValue(p.Name, out var phase)
            ? phase + (p.Negated ? new Rational(1, 2) : Rational.Zero)
            : throw new ArgumentException($"Missing eigenvalue {p.Name}.", nameof(eigenvalues))).ToArray();
        if (values.Count != FreeParameters.Select(p => p.Name).Distinct().Count())
            throw new ArgumentException("Supply only the named starts.", nameof(eigenvalues));
        return Resolve(Projection.Specialize(fieldSize, phases), values);
    }

    private SpinFusionPoint Resolve(SpinVectorRepresentative point, IReadOnlyDictionary<string, Rational> values)
    {
        if (Opposite == null) return new(point, null, null, Branches[0]);
        var q = point.FieldSize;
        var other = OppositeVector(point);
        var branch = Branches.Count == 1 ? Branches[0] : Select(SpinNegation.Reversals(Matches, q, point.FreePhases));
        return new(point, other, OppositeLift!.Evaluate(q, values), branch);
    }

    internal SpinVectorRepresentative OppositeVector(SpinVectorRepresentative point)
    {
        var phases = point.FreePhases.Select(x => ModuloOne(x + new Rational(1, 2))).ToArray();
        return new SpinVectorRepresentative(Opposite!, point.FieldSize, phases, point.Starts);
    }

    internal SpinFusionBranch Select(int? residue, bool canonical = false)
    {
        if (!Center.Volumes) return Branches[0];
        if (residue.HasValue)
            foreach (var b in Branches)
                if (b.ReversalResidues.Contains(residue.Value)) return b;
        // An improper match at a supplied point falls back to distinct.
        // A catalog residue already encodes properness and must match exactly.
        if ((!canonical || residue == null) && Branches[^1].Kind == SpinNegationKind.Distinct) return Branches[^1];
        throw new InvalidOperationException("The marked spectrum is incompatible with its central fusion guards.");
    }
}

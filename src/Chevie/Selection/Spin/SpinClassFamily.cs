using System.Numerics;

namespace Chevie;

/// <summary>One central orbit of Spin lifts for each admissible tuple of canonical starts.</summary>
public sealed class SpinClassFamily
{
    private readonly Lazy<LaurentPolynomial> size;
    /// <summary>Native ordinary class ID scoped to the finite image and field branch.</summary>
    public string Id { get; }
    /// <summary>Ordered return, Cayley, orientation and lift label.</summary>
    public string Label { get; }
    /// <summary>Reference projection and its signed orbit coordinates, before applying the central action.</summary>
    public SpinProjectionFamily Reference { get; }
    /// <summary>Proper negation branch forced by the reference coordinates.</summary>
    public SpinFusionBranch Branch { get; }
    /// <summary>Kernel action in the selected finite image.</summary>
    public SpinQuotientFusion Quotient { get; }
    /// <summary>Indices of the Spin classes representing this image class.</summary>
    public IReadOnlyList<int> Orbit { get; }
    /// <summary>First member in the orbit. On side one the reference lift is V₀x.</summary>
    public SpinFusionMarks Marks { get; }
    /// <summary>Projection in the selected member's own frame.</summary>
    public SpinVectorClass Projection => Marks.Side == 0 ? Reference.Projection : Branch.Fusion.Opposite!;
    /// <summary>Number of free assignments as a polynomial in q.</summary>
    public LaurentPolynomial Multiplicity => Reference.Orbits.Multiplicity;
    /// <summary>Centralizer order in the selected image, including the kernel stabilizer.</summary>
    public LaurentPolynomial CentralizerOrder => Quotient.CentralizerOrder;
    /// <summary>Class size in the selected image.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    internal SpinClassFamily(FamilyIdentity identity, int index, SpinProjectionFamily reference,
        SpinFusionBranch branch, SpinQuotientFusion quotient, IReadOnlyList<int> orbit, LaurentPolynomial order)
    {
        (Reference, Branch, Quotient, Orbit, Marks) = (reference, branch, quotient, orbit, branch.SpinClasses[orbit[0]]);
        size = new(() => order.DivideExact(CentralizerOrder));
        var parts = new List<string> { reference.Orbits.Label };
        if (reference.HasOrderFour) parts.Add("i");
        parts.AddRange(SpinProjectionFamily.FixedLabels(Projection));
        parts.Add(Projection.Orientation.ToString().ToLowerInvariant());
        parts.Add(FormattableString.Invariant($"side {Marks.Side} spinor {Marks.Spinor} lift {Marks.Lift}"));
        Label = string.Join(' ', parts).Trim();
        Id = identity.Id("class", index, Label);
    }

    /// <summary>Checks the orbit capacities and counts classes at a field size on this branch.</summary>
    public BigInteger Count(BigInteger fieldSize) => Reference.Orbits.Count(fieldSize);

    /// <summary>Validates a canonical tuple and converts its lift to the reduced half-determinant section.</summary>
    /// <param name="fieldSize">Odd prime power on this branch, characteristic at most 2⁵³ − 1.</param>
    /// <param name="residues">Canonical residues in four-set order. Omit only if there are no free starts.</param>
    public SpinClassRepresentative Representative(BigInteger fieldSize, IReadOnlyList<BigInteger>? residues = null) =>
        Resolve(Reference.Orbits.Representative(fieldSize, residues ?? []));

    internal SpinClassRepresentative Resolve(SpinOrbitRepresentative starts)
    {
        var reference = Reference.Resolve(starts, out var values);
        if (Marks.Side == 0) return new(this, reference, Marks.Lift);
        var fusion = Branch.Fusion;
        var sign = fusion.OppositeLift!.Evaluate(starts.FieldSize, values);
        return new(this, fusion.OppositeVector(reference), Marks.Lift * sign);
    }
}

/// <summary>One marked vector and covering lift for an actual finite image class.</summary>
public sealed class SpinClassRepresentative
{
    /// <summary>Family supplying the lift orbit and image kernel.</summary>
    public SpinClassFamily Family { get; }
    /// <summary>Signed primary turns in the chosen SO frame, retaining the reference starts.</summary>
    public SpinVectorRepresentative Vector { get; }
    /// <summary>Spinor norm of the transporter.</summary>
    public int Spinor => Family.Marks.Spinor;
    /// <summary>Covering sign after reducing the half determinant in the chosen frame.</summary>
    public int Lift { get; }
    /// <summary>Exact centralizer order in the image.</summary>
    public BigInteger CentralizerOrder { get; }
    /// <summary>Exact number of elements in the image class.</summary>
    public BigInteger ClassSize { get; }

    internal SpinClassRepresentative(SpinClassFamily family, SpinVectorRepresentative vector, int lift)
    {
        (Family, Vector, Lift) = (family, vector, lift);
        CentralizerOrder = PositiveInteger(family.CentralizerOrder.Evaluate(vector.FieldSize));
        ClassSize = PositiveInteger(family.ClassSize.Evaluate(vector.FieldSize));

        static BigInteger PositiveInteger(Rational n) => n.IsInteger && n.Sign > 0 ? n.Numerator :
            throw new InvalidOperationException("Expected a positive integral group invariant.");
    }
}

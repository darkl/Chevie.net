namespace Chevie;

/// <summary>A compressed proper even-SO class family in a selected odd-field branch.</summary>
/// <remarks>Each free slot represents one distinct reciprocal orbit. The connected tuples
/// and proper orientation remain attached to the same rational class.</remarks>
public sealed class SOEvenClassFamily : ReciprocalFamily
{
    /// <summary>Canonical marked class with all local partitions and its proper orientation.</summary>
    public SOEvenJordanClass Class { get; }
    /// <summary>Equivalent connected +1/−1 tuples, with null for an absent space.</summary>
    public IReadOnlyList<(string? PlusOne, string? MinusOne)> Representatives => Class.ConnectedLabels;
    /// <summary>Full rational centralizer order of an individual class.</summary>
    public LaurentPolynomial CentralizerOrder => Class.CentralizerOrder;
    /// <summary>Size of an individual rational class.</summary>
    public LaurentPolynomial ClassSize => Class.ClassSize;
    /// <summary>The two formal summands of each reciprocal trace in input order.</summary>
    public IEnumerable<(SpDeterminantPower Element, SpDeterminantPower Reciprocal)> TracePairs =>
        Orbits.Select(o => o.TracePair());

    internal SOEvenClassFamily(FamilyIdentity identity, int index, SOEvenJordanClass label)
        : this(identity, index, label, new(label.Primary.Select(p => p.Block).ToArray(), 'x')) { }

    private SOEvenClassFamily(FamilyIdentity identity, int index, SOEvenJordanClass label, ReciprocalProfile profile)
        : base(identity.Id("class", index, Title(label, profile.Shape)), Title(label, profile.Shape), profile) => Class = label;

    // The public title uses the full-isometry local label; Representatives
    // retains the actual connected tuple in the selected proper frame.
    private static string Title(SOEvenJordanClass label, string shape)
    {
        var parts = new List<string> { "proper" };
        foreach (var (block, sign) in new[] { (label.Positive, "+"), (label.Negative, "−") })
            if (block != null)
                parts.Add(sign + (block.WittSign == 1 ? " split " : " nonsplit ") + block.Labels[0]);
        if (shape.Length != 0) parts.Add(shape);
        if (label.Orientation != SOOrientation.Unique) parts.Add(label.Orientation.ToString().ToLowerInvariant());
        return string.Join(" ", parts);
    }
}

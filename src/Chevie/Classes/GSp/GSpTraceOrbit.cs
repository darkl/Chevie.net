namespace Chevie;

/// <summary>A decorated trace orbit y = x + μ/x, away from x² = μ.</summary>
/// <remarks>The multiplier is common to every orbit. Field membership and the prescribed norm
/// record the signed return; exact trace period, disjointness and pool capacity are separate
/// class conditions. No concrete finite-field elements are constructed.</remarks>
public sealed class GSpTraceOrbit
{
    internal SpPrimary Block { get; }
    /// <summary>Canonical free eigenvalue name, reserving the multiplier and square-root names.</summary>
    public string Name { get; }
    /// <summary>Frobenius degree of the trace.</summary>
    public int Degree => Block.Degree;
    /// <summary>+1 for split roots over the trace field, −1 for exchanged roots.</summary>
    public int Sign => Block.Sign;
    /// <summary>Jordan partition at one eigenvalue.</summary>
    public IReadOnlyList<int> Partition => Block.Partition;
    /// <summary>Containing field degree, d for split and 2d for nonsplit.</summary>
    public long FieldDegree => Block.FieldDegree;
    /// <summary>Target degree of the prescribed quadratic norm, or null for split roots.</summary>
    public int? NormToDegree => Block.NormToDegree;
    /// <summary>Prescribed norm μ, or null for a split orbit.</summary>
    public GSpMultiplier? NormValue => Sign == -1 ? multiplier : null;
    private readonly GSpMultiplier multiplier;

    internal GSpTraceOrbit(SpPrimary block, string name, GSpMultiplier multiplier) =>
        (Block, Name, this.multiplier) = (block, name, multiplier);

    /// <summary>Formal summands x and μ/x, using the shared exact power representation.</summary>
    /// <remarks>The second summand is a product. A constant multiplier one is omitted.</remarks>
    public (SpDeterminantPower Element, IReadOnlyList<SpDeterminantPower> Reciprocal) TracePair()
    {
        var x = new SpDeterminantPower(Name, FieldDegree, 0, null, null, null, false, 1);
        var factors = new List<SpDeterminantPower>();
        if (multiplier.Constant != 1)
            factors.Add(new(multiplier.Name, 1, 0, multiplier.Constant, null, null, false, 1));
        factors.Add(x with { Exponent = -1 });
        return (x, factors.AsReadOnly());
    }
}

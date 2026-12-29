namespace Chevie;

public sealed partial class GOClassCatalog
{
    /// <summary>Fuses a supplied proper SO class into its full square-multiplier GO orbit.</summary>
    /// <param name="orthogonal">SO class in the same dimension and Witt form.</param>
    /// <param name="scalarOrder">Declared rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SOEvenJordanClass orthogonal, int scalarOrder = 1)
    {
        ArgumentNullException.ThrowIfNull(orthogonal);
        if (orthogonal.Dimension != Dimension || orthogonal.WittSign != WittSign)
            throw new ArgumentException("The SO class has a different dimension or Witt form.", nameof(orthogonal));
        return ClassInfo(orthogonal.Primary.Select(p => p.Block).ToArray(), orthogonal.Positive, orthogonal.Negative, scalarOrder);
    }

    /// <summary>Normalizes two even fixed spaces and primaries of h=g/c on the proper square chart.</summary>
    /// <param name="primary">Distinct reciprocal primaries of h.</param><param name="positive">Even positive-root space or null.</param>
    /// <param name="negative">Even negative-root space or null.</param><param name="scalarOrder">Rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SpPrimary[] primary, SOEvenBlock? positive, SOEvenBlock? negative, int scalarOrder = 1)
    {
        var parts = Sorted(primary);
        if (Rank(parts) + (long)(positive?.Rank ?? 0) + (negative?.Rank ?? 0) != Dimension / 2 ||
            ReciprocalSupply.ProfileWittSign(parts, (positive?.WittSign ?? 1) * (negative?.WittSign ?? 1)) != WittSign)
            throw new ArgumentException("The even spaces and primaries must fill the GO dimension and Witt form.");
        return Checked(new(this, profiles.Square(parts, positive?.Choice, negative?.Choice), scalarOrder));
    }

    /// <summary>Normalizes the two odd fixed spaces on the determinant-reversing square chart.</summary>
    /// <param name="primary">Primaries of h=g/c.</param><param name="positive">Odd positive-root space, including a line.</param>
    /// <param name="negative">Odd negative-root space, including a line.</param>
    /// <param name="negativeDiscriminantSign">+1 or −1; a common similitude joins the two choices.</param>
    /// <param name="scalarOrder">Declared rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SpPrimary[] primary, SOOddBlock positive, SOOddBlock negative,
        int negativeDiscriminantSign = 1, int scalarOrder = 1)
    {
        ArgumentNullException.ThrowIfNull(positive); ArgumentNullException.ThrowIfNull(negative);
        if (negativeDiscriminantSign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(negativeDiscriminantSign));
        var parts = Sorted(primary);
        if (Rank(parts) + (long)positive.Rank + negative.Rank + 1 != Dimension / 2)
            throw new ArgumentException("Two odd fixed spaces and the primaries must fill the GO dimension.");
        return Checked(new(this, profiles.Square(parts, positive.Choice, negative.Choice), scalarOrder));
    }

    /// <summary>Normalizes primaries of g with an optional even quadratic return on the proper nonsquare chart.</summary>
    /// <param name="primary">Distinct μ-reciprocal primaries of g.</param><param name="exchanged">Even SO return over q², consuming twice its rank, or null.</param>
    /// <param name="scalarOrder">Rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SpPrimary[] primary, SOEvenBlock? exchanged = null, int scalarOrder = 1)
    {
        var parts = Sorted(primary);
        if (Rank(parts) + 2L * (exchanged?.Rank ?? 0) != Dimension / 2 ||
            ReciprocalSupply.ProfileWittSign(parts, exchanged?.WittSign ?? 1) != WittSign)
            throw new ArgumentException("The even quadratic return and primaries must fill this GO frame.");
        return Checked(new(this, GOProfiles.Nonsquare(parts, exchanged?.Choice), scalarOrder));
    }

    /// <summary>Normalizes primaries of g with an odd quadratic return on the determinant-reversing nonsquare chart.</summary>
    /// <param name="primary">Distinct μ-reciprocal primaries of g.</param><param name="exchanged">Odd SO return over q², consuming 2 Rank + 1, including a line.</param>
    /// <param name="scalarOrder">Rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SpPrimary[] primary, SOOddBlock exchanged, int scalarOrder = 1)
    {
        ArgumentNullException.ThrowIfNull(exchanged);
        var parts = Sorted(primary);
        if (Rank(parts) + 2L * exchanged.Rank + 1 != Dimension / 2)
            throw new ArgumentException("The odd quadratic return and primaries must fill this GO frame.");
        return Checked(new(this, GOProfiles.Nonsquare(parts, exchanged.Choice), scalarOrder));
    }

    private GOJordanClass Checked(GOJordanClass c) => Contains(c) ? c :
        throw new ArgumentException("The supplied GO class is outside this multiplier, component or scope.");
    private static SpPrimary[] Sorted(SpPrimary[] primary)
    {
        ArgumentNullException.ThrowIfNull(primary);
        foreach (var p in primary) ArgumentNullException.ThrowIfNull(p, nameof(primary));
        return primary.Order(Comparer<SpPrimary>.Create(SpPrimary.Compare)).ToArray();
    }
    private static long Rank(IEnumerable<SpPrimary> primary) =>
        primary.Aggregate(0L, (sum, p) => checked(sum + (long)p.Degree * p.Multiplicity));
}

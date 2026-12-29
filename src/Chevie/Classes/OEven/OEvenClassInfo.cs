namespace Chevie;

public sealed partial class OEvenClassCatalog
{
    /// <summary>Identifies the full isometry class of a supplied rational SO representative.</summary>
    /// <param name="proper">An SO profile of the same dimension and form, in either proper orientation.</param>
    /// <returns>The complete SO fiber in native order, starting with the even frame when two are present.</returns>
    public OEvenJordanClass.Proper ClassInfo(SOEvenJordanClass proper)
    {
        ArgumentNullException.ThrowIfNull(proper);
        if (proper.Dimension != Dimension || proper.WittSign != WittSign)
            throw new ArgumentException("The SO profile has a different dimension or Witt form.", nameof(proper));
        return Checked(proper.Orientation switch
        {
            SOOrientation.Unique => new OEvenJordanClass.Proper(this, proper, null),
            SOOrientation.Even => new OEvenJordanClass.Proper(this, proper, proper.OppositeOrientation()),
            _ => new OEvenJordanClass.Proper(this, proper.OppositeOrientation(), proper)
        });
    }

    /// <summary>Normalizes a proper isometry. With no fixed spaces the even SO frame comes first.</summary>
    /// <param name="primary">One partition per distinct free reciprocal trace orbit.</param>
    /// <param name="positive">Even +1 space with its connected label, or null when absent.</param>
    /// <param name="negative">Even −1 space with its connected label, or null when absent.</param>
    public OEvenJordanClass.Proper ClassInfo(SpPrimary[] primary, SOEvenBlock? positive = null, SOEvenBlock? negative = null) =>
        ClassInfo(new SOEvenJordanClass(Dimension, WittSign, primary, positive, negative,
            positive == null && negative == null ? SOOrientation.Even : null));

    /// <summary>Normalizes a reversing isometry with two odd fixed spaces and a prescribed discriminant.</summary>
    /// <param name="primary">One partition per distinct free reciprocal trace orbit.</param>
    /// <param name="positive">Odd +1 space, including a possible line.</param>
    /// <param name="negative">Odd −1 space, including a possible line.</param>
    /// <param name="negativeDiscriminantSign">Discriminant sign +1 or −1 on the −1 space.</param>
    public OEvenJordanClass.Outer ClassInfo(SpPrimary[] primary, SOOddBlock positive, SOOddBlock negative,
        int negativeDiscriminantSign)
    {
        ArgumentNullException.ThrowIfNull(positive);
        ArgumentNullException.ThrowIfNull(negative);
        if (negativeDiscriminantSign is not (1 or -1))
            throw new ArgumentOutOfRangeException(nameof(negativeDiscriminantSign));
        var parts = OrthogonalJordanBlocks.Sorted(primary);
        if (OrthogonalJordanBlocks.Rank(parts) + positive.Rank + negative.Rank + 1 != Dimension / 2)
            throw new ArgumentException("The two odd fixed spaces and free primaries must fill the dimension.");
        return Checked(Outer(new ReciprocalProfile(parts, 'x'), positive, negative, negativeDiscriminantSign));
    }

    private OEvenJordanClass.Outer Outer(ReciprocalProfile profile, SOOddBlock plus, SOOddBlock minus, int beta)
    {
        var alpha = OrthogonalJordanBlocks.PositiveDiscriminant(QMod4, WittSign, profile.Primary, beta);
        return new(this, profile, plus, minus, alpha, beta);
    }

    private T Checked<T>(T c) where T : OEvenJordanClass => Contains(c) ? c :
        throw new ArgumentException("The isometry lies outside the selected determinant or semisimple scope.");
}

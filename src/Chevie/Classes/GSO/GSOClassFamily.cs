namespace Chevie;

/// <summary>A native GSO class family with immutable replay identity.</summary>
public sealed class GSOClassFamily
{
    /// <summary>Exact native group, dimension, Witt form, residue, index and label ID.</summary>
    public string Id { get; }
    /// <summary>Proper component, multiplier branch, local marks, orientation and full scalar order.</summary>
    public string Label { get; }
    /// <summary>Canonical fixed-multiplier profile with rational connected marks.</summary>
    public GSOJordanClass Class { get; }
    /// <summary>Exact multiplicity summed over (q−1)/2 multipliers, matching the common selector protocol.</summary>
    public LaurentPolynomial Multiplicity => Class.ClassMultiplicity * (LaurentPolynomial.Variable - 1) * new Rational(1, 2);
    internal GSOClassFamily(FamilyIdentity identity, int index, GSOJordanClass label)
    {
        Class = label;
        var parts = new List<string> { "proper", label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Square ? "square" : "nonsquare" };
        foreach (var (b, sign) in new[] { (label.Positive, "+"), (label.Negative, "−"), (label.Exchanged, "return") })
            if (b != null) parts.Add(sign + (b.WittSign == 1 ? " split " : " nonsplit ") + b.Labels[0]);
        parts.AddRange(label.Primary.Select(p => ReciprocalLabels.Primary(p.Degree, p.Sign, p.Partition)));
        if (label.Orientation != SOOrientation.Unique) parts.Add(label.Orientation.ToString().ToLowerInvariant());
        parts.Add("scalar " + label.FullScalarOrder);
        Label = string.Join(' ', parts);
        Id = identity.Id("class", index, Label);
    }
}

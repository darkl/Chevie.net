namespace Chevie;

/// <summary>A full GO class family with native replay identity and a fixed-multiplier profile.</summary>
public sealed class GOClassFamily
{
    /// <summary>Stable native group, dimension, form, residue, index and label ID.</summary>
    public string Id { get; }
    /// <summary>Component, multiplier branch, fixed labels/discriminants, primaries and scalar order.</summary>
    public string Label { get; }
    /// <summary>Canonical marked GO class family at one fixed multiplier.</summary>
    public GOJordanClass Class { get; }
    /// <summary>Exact multiplicity over all (q−1)/2 multipliers in this branch, in the common native selector convention.</summary>
    public LaurentPolynomial Multiplicity => Class.ClassMultiplicity * (LaurentPolynomial.Variable - 1) * new Rational(1, 2);
    internal GOClassFamily(FamilyIdentity identity, int index, GOJordanClass label)
    {
        Class = label;
        var parts = new List<string> { label.DeterminantSign == 1 ? "proper" : "outer",
            label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Square ? "square" : "nonsquare" };
        switch (label.RationalMarks[0])
        {
            case GOClassMark.Square s:
                Even("+", s.Positive); Even("−", s.Negative); break;
            case GOClassMark.SquareOuter s:
                parts.Add(FormattableString.Invariant($"+ {s.Positive.UnipotentLabel} {s.PositiveDiscriminantSign}"));
                parts.Add(FormattableString.Invariant($"− {s.Negative.UnipotentLabel} {s.NegativeDiscriminantSign}")); break;
            case GOClassMark.Nonsquare n: Even("return", n.Exchanged); break;
            case GOClassMark.NonsquareOuter n: parts.Add("return " + n.Exchanged.UnipotentLabel); break;
        }
        parts.AddRange(label.Primary.Select(p => ReciprocalLabels.Primary(p.Degree, p.Sign, p.Partition)));
        if (label.Orientation != null && label.Orientation != SOOrientation.Unique)
            parts.Add(label.Orientation.Value.ToString().ToLowerInvariant());
        parts.Add("scalar " + label.ScalarOrder);
        Label = string.Join(' ', parts);
        Id = identity.Id("class", index, Label);

        void Even(string name, SOEvenBlock? b)
        {
            if (b != null) parts.Add(name + (b.WittSign == 1 ? " split " : " nonsplit ") + b.Labels[0]);
        }
    }
}

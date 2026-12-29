using System.Numerics;

namespace Chevie;

/// <summary>An exact ordinary O±(2n,q) expression on a supplied marked class for odd q.</summary>
/// <remarks>On a proper class the restriction is evaluated in the canonical SO frame.
/// On a reversing class the sign of the extension and the odd-space discriminants
/// enter the trace. A character induced from two frames vanishes there.</remarks>
public sealed class OEvenCharacterExpression
{
    private readonly OEvenCharacterCatalog catalog;
    /// <summary>The selected character with its signed extension or induced pair.</summary>
    public OEvenCharacterFamily Character { get; }
    /// <summary>The supplied proper fiber or reversing class with its rational marks.</summary>
    public OEvenJordanClass Class { get; }
    /// <summary>Required odd residue of q modulo four.</summary>
    public int QMod4 => catalog.QMod4;
    /// <summary>Generic degree, including the index of the SO graph stabilizer.</summary>
    public LaurentPolynomial Degree => Character.Degree;
    /// <summary>Class eigenvalue names x1, x2, … and containing field degrees in canonical orbit order.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Variables => Class.Inputs;
    /// <summary>Ordered coefficients, free determinant arguments and prescribed quadratic powers.</summary>
    /// <remarks>The sign of −1 is resolved after collection on the selected residue branch.</remarks>
    public IReadOnlyList<SOEvenCharacterTerm> Terms { get; }

    internal OEvenCharacterExpression(OEvenCharacterCatalog catalog, OEvenCharacterFamily row, OEvenJordanClass label,
        int maximumTerms)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        if (label.Catalog.Dimension != catalog.Dimension || label.Catalog.WittSign != catalog.WittSign ||
            label.Catalog.QMod4 != catalog.QMod4)
            throw new ArgumentException("The supplied class must have the same dimension, Witt form and odd residue.", nameof(label));
        (this.catalog, Character, Class) = (catalog, row, label);
        Terms = Localize(maximumTerms);
    }

    // FullOrthogonalExpression.ts and OrthogonalSimilitudeSource.ts (MIT).
    private IReadOnlyList<SOEvenCharacterTerm> Localize(int budget)
    {
        if (Class is OEvenJordanClass.Outer outer)
        {
            if (Character.Extension == OEvenExtension.Induced) return [];
            return OEvenOuterTraces.Collect(Character.Orthogonal, (int)Character.Extension, outer.Primary,
                outer.Positive, outer.Negative, outer.NegativeDiscriminantSign, budget).EvenTerms(QMod4);
        }

        var label = ((OEvenJordanClass.Proper)Class).Canonical;
        var first = SOEvenLocalization.Collect(label, Character.Orthogonal, budget);
        if (Character.Extension != OEvenExtension.Induced) return first.EvenTerms(QMod4);

        // Keep the class fixed while transporting the character to the
        // opposite frame. Summing over the class fiber would count it twice.
        var sum = new OrthogonalCharacterSums(budget);
        sum.AddSource(first);
        sum.AddSource(SOEvenLocalization.Collect(label, Character.Restriction[1], budget));
        return sum.EvenTerms(QMod4);
    }

    /// <summary>Validates both marked domains, including for a zero expression.</summary>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">One rational turn per exact class variable name.</param>
    /// <param name="exponents">One integer per free dual orbit in character input order.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) => _ = ValidatedPhases(fieldSize, eigenvalues, exponents);

    private Rational[] ValidatedPhases(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents)
    {
        catalog.ValidateParameters(Character.Id, fieldSize, exponents);
        var phases = SelectorPhases.Named(eigenvalues, Variables.Count, i => Variables[i].Name);
        Class.ValidatePhases(fieldSize, phases);
        return phases;
    }

    /// <summary>Checks all marks and evaluates every determinant and spinor phase exactly.</summary>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">One rational turn per exact class variable name.</param>
    /// <param name="exponents">One integer per free dual orbit in character input order.</param>
    /// <returns>Integral degree, exact value and contributions in the order of <see cref="Terms"/>.</returns>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        SpecializeValidated(fieldSize, ValidatedPhases(fieldSize, eigenvalues, exponents), exponents);

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeValidated(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        new SpSpecialization(Variables.Select(v => v.Name), fieldSize, phases, exponents).SumEvenOrthogonal(Degree, Terms);
}

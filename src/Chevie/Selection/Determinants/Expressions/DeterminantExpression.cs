using System.Numerics;

namespace Chevie;

/// <summary>One ordered determinant projector with symbolic phases and exact coefficients in √q.</summary>
/// <remarks>Multiply the sum in the applicable Gauss case by the common central phase.
/// The full stabilizer acts on the expanded lift. The quotient uses the generator raised
/// to <see cref="DeterminantCharacterFamily.Stride"/> for its constituent projection.</remarks>
public sealed class DeterminantExpression
{
    /// <summary>Field branch and central presentation for this pair.</summary>
    public TypeAFieldBranch Branch { get; }
    /// <summary>Selected row with its constituent index and expanded orbit permutation.</summary>
    public DeterminantCharacterFamily Character { get; }
    /// <summary>Selected column with its obstruction and determinant mark.</summary>
    public DeterminantClassFamily Class { get; }
    /// <summary>Degree of the individual constituent as a polynomial in q.</summary>
    public LaurentPolynomial Degree => Character.Degree;
    /// <summary>Class origin in the Whittaker ordering modulo the full self-twist order.</summary>
    public int OriginPower { get; }
    /// <summary>Square class of the chosen additive scale relative to the absolute trace.</summary>
    public int AdditiveCharacterSquareClass { get; }
    /// <summary>Scalar and torus phase data common to every summand.</summary>
    public DeterminantCentralFactor CentralFactor { get; }
    /// <summary>Disjoint Gauss cases, or one unconditional sum when the normalization is fixed.</summary>
    public IReadOnlyList<DeterminantCase> Cases { get; }

    internal DeterminantExpression(TypeAFieldBranch branch, DeterminantCharacterFamily row,
        DeterminantClassFamily column, int originPower, int additiveCharacterSquareClass, int maximumTerms)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        if (additiveCharacterSquareClass is not (1 or -1) ||
            branch.Characteristic == 2 && additiveCharacterSquareClass != 1)
            throw new ArgumentException("Use +1 in characteristic two and ±1 otherwise.", nameof(additiveCharacterSquareClass));

        Branch = branch;
        Character = row;
        Class = column;
        OriginPower = (int)DeterminantArithmetic.Mod(originPower, row.ScalarOrder);
        AdditiveCharacterSquareClass = additiveCharacterSquareClass;
        CentralFactor = new(branch.Step, row, column);
        var traces = DeterminantTrace.Build(branch, row, column, OriginPower, additiveCharacterSquareClass, maximumTerms);
        Cases = Array.AsReadOnly(DeterminantGauss.Cases(branch, traces, additiveCharacterSquareClass)
            .Select(g => new DeterminantCase(g.FieldResidue, Array.AsReadOnly(g.Alternatives),
                Array.AsReadOnly(traces.SelectMany(c => c.Terms(g.Unit)).ToArray()))).ToArray());
    }

    /// <summary>Returns the common scalar and central torus phase in turns in [0, 1).</summary>
    /// <exception cref="ArgumentException">A family, mark or field does not match.</exception>
    public Rational CentralPhase(DeterminantCharacter row, DeterminantClass column)
    {
        ArgumentNullException.ThrowIfNull(row);
        ArgumentNullException.ThrowIfNull(column);
        if (row.Family.Id != Character.Id || column.Family.Id != Class.Id || row.FieldSize != column.FieldSize)
            throw new ArgumentException("Use the selected marked families over the same field.");
        return DeterminantCentralFactor.Phase(row, column);
    }

    /// <summary>Resolves all character and central phases at the marked pair, leaving √q formal.</summary>
    /// <param name="row">Canonical representative of the selected character family.</param>
    /// <param name="column">Canonical representative of the selected class family over the same field.</param>
    /// <exception cref="ArgumentException">A family, mark or field does not match.</exception>
    public CyclotomicHalfPolynomial PolynomialValue(DeterminantCharacter row, DeterminantClass column)
    {
        var central = CentralPhase(row, column);
        var q = row.FieldSize;
        var field = PrimePower.Validate(q);
        var terms = Cases.Single(c => c.Matches(field)).Terms;
        var factors = row.Lift.Select(p => (p.Degree, p.Partition)).ToArray();
        var spectrum = new TypeADualSpectrum(factors, q, row.Exponents, Branch.Step == -1);
        var dual = TypeATraceDomain.ValidateTwist(spectrum, Character.ScalarOrder, Character.Permutation,
            factors.Select(f => f.Degree));
        var eigenvalues = column.Lift.Select(Phase).ToArray();
        var names = column.Lift.Select((_, i) => OrdinaryCharacterSelector.Name('x', i)).ToArray();
        var sum = new SortedDictionary<int, Cyclotomic>();
        foreach (var component in terms.GroupBy(t => t.Order))
        {
            var exponents = component.First().Coordinates.Select(c => c.Exponent(q, dual, Branch.Step)).ToArray();
            var pairing = new CharacterPhases(q, names, eigenvalues, exponents);
            foreach (var term in component)
            {
                if (term.Coefficient.Coefficients.Count == 0) continue;
                var phase = pairing.Pair(term.Arguments, p => pairing.Power(pairing[p.Orbit],
                    p.FrobeniusPower + p.InverseConjugatePower, p.Exponent, p.FieldDegree, p.NormDegree,
                    p.InverseConjugatePower != 0));
                term.Coefficient.AddTo(sum, pairing.Theta(central + phase));
            }
        }
        return new(sum);

        Rational Phase(DeterminantPrimary primary)
        {
            var even = primary.Degree % 2 == 0;
            var modulus = BigInteger.Pow(q, primary.Degree) - (even ? 1 : Branch.Step);
            return TypeAClassPhases.ModuloOne(new Rational((even ? Branch.Step : 1) * primary.Exponent, modulus));
        }
    }

    /// <summary>Evaluates the phase polynomial exactly, extracting square factors from the field size.</summary>
    /// <param name="row">Canonical representative of the selected character family.</param>
    /// <param name="column">Canonical representative of the selected class family over the same field.</param>
    /// <returns>Individual constituent degree and cyclotomic coordinates of A + B√d.</returns>
    public DeterminantValue Specialize(DeterminantCharacter row, DeterminantClass column) =>
        PolynomialValue(row, column).Evaluate(PrimePower.Validate(row.FieldSize), row.Degree);
}

using System.Numerics;

namespace Chevie;

/// <summary>The complete individual Sp character expression descended to one marked PSp class family.</summary>
/// <remarks>The residue selects one exact Gauss normalization. A term coefficient is
/// RationalPart + G·GaussCoefficient, where G is √q for q ≡ 1 and i√q for q ≡ 3 modulo four.</remarks>
public sealed class PSpCharacterExpression
{
    /// <summary>Center-trivial individual character family.</summary>
    public PSpCharacterFamily Character { get; }
    /// <summary>Canonical decorated scalar quotient class.</summary>
    public PSpClassFamily Class { get; }
    /// <summary>Required odd residue of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Existing individual Sp expression on the canonical lift, before scalar-stratum validation.</summary>
    public SpSelectedExpression Native { get; }
    /// <summary>Positive generic degree of the selected individual irreducible.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Fixed-factor sign at −I, before the weighted free determinant signs.</summary>
    public int CoreCentralSign { get; }
    /// <summary>Complete native ordered terms on QMod4, retaining Gauss and fixed quadratic powers.</summary>
    public IReadOnlyList<SpInvolutionTerm> Terms { get; }

    internal PSpCharacterExpression(PSpCharacterFamily row, PSpClassFamily column, int residue, int budget)
    {
        (Character, Class, QMod4) = (row, column, residue);
        Native = new(row.Data, column.Lift, budget);
        if (Native.Orthogonal is { } orthogonal)
        {
            var branch = orthogonal.Branches[residue == 1 ? 0 : 1];
            (Terms, CoreCentralSign) = (branch.Terms, branch.CoreCentralSign);
        }
        else
        {
            CoreCentralSign = 1;
            Terms = Array.AsReadOnly(Native.Levi!.Terms.Select(t => new SpInvolutionTerm(t.Coefficient,
                LaurentPolynomial.Zero, t.Arguments.Select(a => a.ToArray()).ToArray(), [])).ToArray());
        }
    }

    /// <summary>Checks all field, name, signed-orbit, parity and decorated scalar conditions without cyclotomic evaluation.</summary>
    /// <param name="fieldSize">Odd prime power on QMod4, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly the class Inputs names, with supplied rational turns.</param>
    /// <param name="exponents">Free determinant starts in Character.Inputs order.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) =>
        _ = new PSpRepresentative(Character, Class, QMod4, fieldSize, eigenvalues, exponents);

    /// <summary>Validates the supplied marked lift and evaluates the complete exact Sp expression.</summary>
    /// <param name="fieldSize">Odd prime power on QMod4; extension sizes are arbitrary precision.</param>
    /// <param name="eigenvalues">Exactly the case-sensitive class Inputs names, as rational turns.</param>
    /// <param name="exponents">Unreduced free starts with the selected parity marks.</param>
    /// <returns>The individual positive degree and exact cyclotomic radical value.</returns>
    /// <exception cref="ArgumentException">A field branch, orbit, parity, name or scalar-stratum condition fails.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, CyclotomicRadicalValue Value) Specialize(BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        SpecializeValidated(new(Character, Class, QMod4, fieldSize, eigenvalues, exponents));

    internal (BigInteger Degree, CyclotomicRadicalValue Value) SpecializeValidated(PSpRepresentative point)
    {
        if (point.Character.Id != Character.Id || point.Class.Id != Class.Id)
            throw new ArgumentException("The validated marks belong to another character or class family.", nameof(point));
        var marks = new SpSpecialization(Class.Lift, point.FieldSize, point.Phases, point.Exponents);
        if (Native.Orthogonal is { } orthogonal) return marks.OrderedSum(orthogonal, point.Field);
        var value = marks.Sum(Degree, Native.Levi!.Terms.Select(t => (t.Coefficient, marks.DeterminantPhase(t.Arguments))));
        return (value.Degree, new(value.Value));
    }
}

/// <summary>One ordered PSp term window with its complete marked identities and residue condition.</summary>
/// <param name="Character">Individual center-trivial character family.</param>
/// <param name="Class">Canonical decorated scalar quotient class.</param>
/// <param name="QMod4">Required field residue modulo four.</param>
/// <param name="Terms">Requested ordered terms, with their exact Gauss coefficients.</param>
public sealed record PSpExpressionPage(PSpCharacterFamily Character, PSpClassFamily Class,
    int QMod4, OrdinaryPage<SpInvolutionTerm> Terms)
{
    /// <summary>Positive individual degree, independent of the term window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

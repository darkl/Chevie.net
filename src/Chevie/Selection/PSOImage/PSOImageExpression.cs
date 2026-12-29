using System.Numerics;

namespace Chevie;

/// <summary>An immutable marked point of SO(q)/{±I}, retaining its canonical SO lift.</summary>
/// <remarks>To negate the lift exchange the fixed roots and translate each free turn by 1/2.
/// Keep the proper frame attached to the transported marks.</remarks>
public sealed class PSOImageRepresentative
{
    /// <summary>Selected character with its determinant parity marks.</summary>
    public PSOImageCharacterFamily Character { get; }
    /// <summary>Selected class with its decorated scalar stabilizer.</summary>
    public PSOImageClassFamily Class { get; }
    /// <summary>Validated SO point in the selected proper frame.</summary>
    public SOEvenRepresentative Lift { get; }
    /// <summary>Compatible odd prime power.</summary>
    public BigInteger FieldSize => Lift.FieldSize;
    /// <summary>Copied rational turns in the original SO marking.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Lift.Eigenvalues;
    /// <summary>Copied determinant starts in the original SO order.</summary>
    public IReadOnlyList<BigInteger> Exponents => Lift.Exponents;

    internal PSOImageRepresentative(PSOImageCharacterFamily row, PSOImageClassFamily column, int residue,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        (Character, Class) = (row, column);
        SelectorFields.OddResidue(fieldSize, residue);
        Lift = new(row.Lift, column.Lift, fieldSize, eigenvalues, exponents);
        ReciprocalDescent.ValidateParity(row.QuadraticSigns, Exponents, nameof(exponents));
        // The spectrum sees the full scalar order, even when −I exchanges proper frames.
        var spectrum = ReciprocalScalarAction.Spectrum(column.Lift.Class.Primary, fieldSize, Eigenvalues);
        ReciprocalScalarAction.Validate(spectrum, column.SelfDualFixed, column.FullScalarOrder, nameof(eigenvalues));
    }
}

/// <summary>One exact SO trace on a scalar orbit, with the dual parities fixed by the finite-image family.</summary>
public sealed class PSOImageExpression
{
    /// <summary>Center-trivial character of the selected image.</summary>
    public PSOImageCharacterFamily Character { get; }
    /// <summary>Class of the finite image and its chosen SO frame.</summary>
    public PSOImageClassFamily Class { get; }
    /// <summary>Original selected SO expression before restricting the marked domain to the quotient family.</summary>
    public SOEvenSelectedExpression Native { get; }
    /// <summary>Required residue of the odd field size modulo four.</summary>
    public int QMod4 => Native.QMod4;
    /// <summary>Positive generic degree in q.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Exact SO terms in native order with the sign of −1 resolved.</summary>
    public IReadOnlyList<SOEvenCharacterTerm> Terms => Native.Terms;

    internal PSOImageExpression(PSOImageCharacterFamily row, PSOImageClassFamily column, SOEvenSelectedExpression native) =>
        (Character, Class, Native) = (row, column, native);

    /// <summary>Validates the field, signed periods, parities and decorated stabilizer, then evaluates every term.</summary>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named rational turns of the SO lift.</param>
    /// <param name="exponents">One integer per free SO dual factor in input order.</param>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        var point = new PSOImageRepresentative(Character, Class, QMod4, fieldSize, eigenvalues, exponents);
        return Native.Specialize(point.Lift);
    }
}

/// <summary>One term window with the original finite-image families and field branch.</summary>
/// <param name="Character">Parity-marked character family.</param>
/// <param name="Class">Class family and its proper scalar order.</param>
/// <param name="QMod4">Required odd residue modulo four.</param>
/// <param name="Terms">Ordered terms in the requested window.</param>
public sealed record PSOImageExpressionPage(PSOImageCharacterFamily Character, PSOImageClassFamily Class,
    int QMod4, OrdinaryPage<SOEvenCharacterTerm> Terms)
{
    /// <summary>Full generic degree, independent of the term window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

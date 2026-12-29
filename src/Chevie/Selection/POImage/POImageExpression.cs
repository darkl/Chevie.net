using System.Numerics;

namespace Chevie;

/// <summary>An immutable marked character and class of O±(2n,q)/{±I}, with a canonical O lift.</summary>
public sealed class POImageRepresentative
{
    /// <summary>Center-trivial family and its chosen determinant parities.</summary>
    public POImageCharacterFamily Character { get; }
    /// <summary>Class family with its scalar stabilizer and determinant component.</summary>
    public POImageClassFamily Class { get; }
    /// <summary>Validated covering point with its original O inputs.</summary>
    public OEvenRepresentative Lift { get; }
    /// <summary>Compatible odd prime power.</summary>
    public BigInteger FieldSize => Lift.FieldSize;
    /// <summary>Copied rational turns of the chosen isometry lift.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Lift.Eigenvalues;
    /// <summary>Copied determinant exponents in the O input order.</summary>
    public IReadOnlyList<BigInteger> Exponents => Lift.Exponents;

    internal POImageRepresentative(OEvenCharacterCatalog cover, POImageCharacterFamily row, POImageClassFamily column,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        (Character, Class) = (row, column);
        Lift = cover.Representative(row.Lift.Id, column.Lift.Id, fieldSize, eigenvalues, exponents);
        ReciprocalDescent.ValidateParity(row.QuadraticSigns, Exponents, nameof(exponents));
        column.ValidateStabilizer(fieldSize, Eigenvalues);
    }
}

/// <summary>A center-trivial O trace on a marked class of the finite projective isometry group.</summary>
public sealed class POImageExpression
{
    private readonly OEvenCharacterCatalog cover;
    /// <summary>Selected character with its Clifford mark and free determinant parities.</summary>
    public POImageCharacterFamily Character { get; }
    /// <summary>Scalar orbit of the selected O class.</summary>
    public POImageClassFamily Class { get; }
    /// <summary>Original trace on the O lift before imposing the quotient parity and stabilizer conditions.</summary>
    public OEvenSelectedExpression Native { get; }
    /// <summary>Required residue of q modulo four.</summary>
    public int QMod4 => Native.QMod4;
    /// <summary>Generic degree of the projective irreducible.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Ordered O coefficients and marked arguments with the sign of −1 resolved.</summary>
    public IReadOnlyList<SOEvenCharacterTerm> Terms => Native.Terms;

    internal POImageExpression(OEvenCharacterCatalog cover, POImageCharacterFamily row, POImageClassFamily column, int limit)
    {
        (this.cover, Character, Class) = (cover, row, column);
        Native = cover.Expression(row.Lift.Id, column.Lift.Id, limit);
    }

    /// <summary>Validates both quotient marks and evaluates the trace and its individual contributions.</summary>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named rational turns of the canonical O lift.</param>
    /// <param name="exponents">One integer per free dual orbit in input order.</param>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        var point = new POImageRepresentative(cover, Character, Class, fieldSize, eigenvalues, exponents);
        return Native.Replay(point.Lift);
    }
}

/// <summary>A term window retaining the scalar orbit, Clifford choice and field branch.</summary>
/// <param name="Character">Selected center-trivial row.</param>
/// <param name="Class">Selected image class.</param>
/// <param name="QMod4">Required odd residue.</param>
/// <param name="Terms">Terms in the requested window.</param>
public sealed record POImageExpressionPage(POImageCharacterFamily Character, POImageClassFamily Class,
    int QMod4, OrdinaryPage<SOEvenCharacterTerm> Terms)
{
    /// <summary>Generic degree of the full character, independent of the window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

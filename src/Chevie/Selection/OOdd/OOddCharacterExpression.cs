using System.Numerics;

namespace Chevie;

/// <summary>One ordered term of an odd isometry character or its finite projective descent.</summary>
public sealed class OOddCharacterTerm
{
    /// <summary>Exact coefficient after applying the SO sign on the selected residue branch.</summary>
    public LaurentPolynomial Coefficient { get; }
    /// <summary>Products in free SO determinant-character order.</summary>
    public IReadOnlyList<IReadOnlyList<SpDeterminantPower>> Arguments { get; }
    /// <summary>Fixed quadratic powers followed, for a negative central character, by c to power one.</summary>
    public IReadOnlyList<GSpCharacterPower> Powers { get; }

    internal OOddCharacterTerm(SOOddCharacterTerm source, int residue, OOddClassFamily column, bool signed)
    {
        Coefficient = source.CoefficientAt(residue);
        Arguments = source.Arguments;
        var n = source.QuadraticPowers.Count;
        if (n == 0 && !signed)
        {
            Powers = [];
            return;
        }
        var powers = new GSpCharacterPower[signed ? n + 1 : n];
        for (var i = 0; i < n; i++)
        {
            var p = source.QuadraticPowers[i];
            var variable = column.Inputs.Single(x => x.Name == p.Orbit);
            powers[i] = new(new CharacterArgument.Eigenvalue(variable.Name, variable.FieldDegree), p.Exponent);
        }
        // The sign is a fixed phase in the native expression, even on the positive component.
        if (signed) powers[n] = new(column.ScalarSign == -1 ? CharacterArguments.MinusOne : CharacterArguments.One,
            LaurentPolynomial.One);
        Powers = Array.AsReadOnly(powers);
    }
}

// OrthogonalVariantExpression.ts (MIT, see PROVENANCE.md).
/// <summary>Complete ordinary value in odd dimension on a fixed field residue and scalar component.</summary>
public sealed class OOddCharacterExpression
{
    /// <summary>Selected irreducible family.</summary>
    public OOddCharacterFamily Character { get; }
    /// <summary>Selected rational class family.</summary>
    public OOddClassFamily Class { get; }
    /// <summary>Required residue of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Complete SO value on h before taking the residue and central character.</summary>
    public SOOddCharacterExpression Orthogonal { get; }
    /// <summary>Positive ordinary degree, independent of the central character.</summary>
    public LaurentPolynomial Degree => Orthogonal.Degree;
    /// <summary>Ordered SO terms with their fixed powers on this component.</summary>
    public IReadOnlyList<OOddCharacterTerm> Terms { get; }

    internal OOddCharacterExpression(OOddCharacterFamily row, OOddClassFamily column, int residue, SOOddCharacterExpression source)
    {
        (Character, Class, QMod4, Orthogonal) = (row, column, residue, source);
        Terms = Array.AsReadOnly(source.Terms.Select(t => new OOddCharacterTerm(t, residue, column, row.CentralSign == -1)).ToArray());
    }

    /// <summary>Validates the normalized SO marks and specializes every term, including the fixed scalar power.</summary>
    /// <param name="fieldSize">Odd prime power in this branch, of characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly the named eigenvalues of h, expressed in rational turns.</param>
    /// <param name="exponents">Free SO character exponents in input order.</param>
    /// <exception cref="ArgumentException">A field, name, count or reciprocal-orbit condition fails.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        SpecializeValidated(new(Character, Class, QMod4, fieldSize, eigenvalues, exponents));

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeValidated(
        OOddRepresentative point)
    {
        var result = Orthogonal.SpecializeValidated(point.FieldSize, point.Marks.Phases, point.Exponents);
        if (Character.CentralSign != -1 || Class.ScalarSign != -1) return result;
        var terms = result.Terms.Select(t => new SpCharacterContribution(t.Coefficient, -t.Theta)).ToArray();
        return (result.Degree, -result.Value, Array.AsReadOnly(terms));
    }
}

/// <summary>A window of terms retaining the selected identities and field branch.</summary>
/// <param name="Character">Character family including the central sign in O.</param>
/// <param name="Class">Rational family including the determinant component in O.</param>
/// <param name="QMod4">Selected field residue.</param>
/// <param name="Terms">Ordered terms in this window.</param>
public sealed record OOddExpressionPage(OOddCharacterFamily Character, OOddClassFamily Class, int QMod4,
    OrdinaryPage<OOddCharacterTerm> Terms)
{
    /// <summary>Positive ordinary degree for the complete row.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

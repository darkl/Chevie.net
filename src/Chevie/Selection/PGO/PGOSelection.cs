using System.Numerics;

namespace Chevie;

/// <summary>An immutable selected PGO pair and its validated GO representative.</summary>
/// <remarks>The multiplier character is solved on the original starts. Scaling the GO lift
/// multiplies mu by the scalar squared and c by the scalar. Only nonsquare-chart primaries
/// scale with the lift, since square-chart primaries belong to g/c.</remarks>
public sealed class PGORepresentative
{
    /// <summary>Native parity-marked character ID and family.</summary>
    public PGOCharacterFamily Character { get; }
    /// <summary>Projective class ID and scalar stabilizer stratum.</summary>
    public PGOClassFamily Class { get; }
    /// <summary>Original GO selector representative with omega appended.</summary>
    public GORepresentative Lift { get; }
    /// <summary>Validated odd prime-power field size.</summary>
    public BigInteger FieldSize => Lift.FieldSize;
    /// <summary>Copied rational turns on the original marked lift.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Lift.Eigenvalues;
    /// <summary>Copied unreduced determinant starts, without the dependent multiplier.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }
    /// <summary>Unreduced center-trivial multiplier exponent on this Clifford branch.</summary>
    public BigInteger MultiplierExponent => Lift.Exponents[^1];

    internal PGORepresentative(GOCharacterCatalog cover, PGOCharacterFamily row, PGOClassFamily column,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        (Character, Class) = (row, column);
        SelectorFields.OddResidue(fieldSize, cover.QMod4);
        var (digits, omega) = row.Descent.LiftDigits(fieldSize, exponents);
        Lift = new(cover, row.Lift, column.Lift, fieldSize, eigenvalues, [.. digits, omega]);
        Exponents = Array.AsReadOnly(digits);
    }
}

public sealed partial class PGOCharacterCatalog
{
    private readonly LastExpression<(string Row, string Column, int Budget), PGOCharacterExpression> previous = new();

    /// <summary>Descends a complete selected GO trace, retaining the multiplier argument on every term.</summary>
    /// <param name="characterId">Native PGO character ID.</param><param name="classId">Native PGO class ID.</param>
    /// <param name="maximumTerms">Positive budget for the complete underlying expansion.</param>
    public PGOCharacterExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId);
        var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () => new(cover, row, column, maximumTerms));
    }

    /// <summary>Reads an ordered window of a complete selected symbolic value.</summary>
    /// <param name="characterId">Native PGO character ID.</param><param name="classId">Native PGO class ID.</param>
    /// <param name="offset">Nonnegative term offset.</param><param name="limit">Positive page size.</param>
    /// <param name="maximumTerms">Complete expansion budget, independent of page size.</param>
    public PGOExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32,
        int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        var e = Expression(characterId, classId, maximumTerms);
        return new(e.Character, e.Class, QMod4, window.Read(e.Terms));
    }

    /// <summary>Validates and copies both sets of supplied marks without expanding a character value.</summary>
    /// <param name="characterId">Native PGO character ID.</param><param name="classId">Native PGO class ID.</param>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Rational class turns in the marked GO frame.</param>
    /// <param name="exponents">Free determinant starts in input order.</param>
    public PGORepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(cover, Character(characterId), Class(classId), fieldSize, eigenvalues, exponents);

    /// <summary>Evaluates the exact projective value with the multiplier exponent determined by the row.</summary>
    /// <param name="characterId">Native PGO character ID.</param><param name="classId">Native PGO class ID.</param>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named rational class turns on the lift, including mu and c.</param>
    /// <param name="exponents">Free determinant starts without omega.</param>
    /// <param name="maximumTerms">Positive complete expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays an immutable point in an identically scoped PGO selector.</summary>
    /// <param name="point">Validated character and class marks with the original scalar lift.</param>
    /// <param name="maximumTerms">Positive complete expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        PGORepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id, maximumTerms).Native.SpecializeValidated(point.Lift.Marked);
    }

    /// <summary>Evaluates a supplied GO representative after checking triviality on every rational scalar.</summary>
    /// <remarks>Either solution for omega is accepted together with its original connected lift.
    /// The scalar congruence is required even when the character vanishes on the chosen component.</remarks>
    /// <param name="lift">Validated GO pair in this vector frame, including the supplied omega.</param>
    /// <param name="maximumTerms">Positive complete expansion budget.</param>
    /// <exception cref="ArgumentException">The lift belongs to another frame or has nontrivial scalar action.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeLift(
        GORepresentative lift, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(lift);
        var row = cover.Character(lift.Character.Id);
        ProjectiveOrthogonalDescent.RequireTrivialCenter(row.Connected, lift.FieldSize, lift.Exponents);
        return cover.Specialize(lift, maximumTerms);
    }
}

using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens the Spin catalogs and vector-source ordinary values in odd characteristic.</summary>
    /// <param name="dimension">Vector dimension, at least three.</param>
    /// <param name="qMod8">Required field size modulo eight, one of 1, 3, 5 and 7.</param>
    /// <param name="wittSign">+1 for split or odd dimension, −1 for nonsplit even dimension.</param>
    /// <param name="image">Spin or a finite image of its rational points. The half-spin images require split
    /// dimension divisible by four, at least eight.</param>
    public static SpinCharacterCatalog Spin(int dimension, int qMod8, int wittSign = 1, SpinImage image = SpinImage.Spin) =>
        new(dimension, qMod8, wittSign, image);
}

public sealed partial class SpinCharacterCatalog
{
    private readonly LastExpression<(string, string, int, string?), SpinVectorExpression> last = new();

    /// <summary>Localizes an individual vector-source character at the selected signed class.</summary>
    /// <param name="characterId">Row ID from <see cref="Page"/>.</param>
    /// <param name="classId">Column ID from <see cref="SpinClassCatalog.Page"/>.</param>
    /// <param name="maximumTerms">Positive budget for the complete SO expansion, independent of paging.</param>
    /// <param name="minusOneLabel">Optional connected negative SO label in odd dimension.
    /// The first native label is used by default. Even dimension uses the class orientation.</param>
    /// <exception cref="NotSupportedException">The source is a paired packet or a faithful character.</exception>
    public SpinVectorExpression Expression(string characterId, string classId, int maximumTerms = 100_000,
        string? minusOneLabel = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        return last.Get((characterId, classId, maximumTerms, minusOneLabel),
            () => new(Family(characterId), Classes.Family(classId), maximumTerms, minusOneLabel));
    }

    /// <summary>Reads a contiguous window of the affine Spin terms, retaining the selected marks.</summary>
    /// <param name="characterId">Native row ID.</param>
    /// <param name="classId">Native column ID.</param>
    /// <param name="offset">Zero-based offset or the previous NextOffset.</param>
    /// <param name="limit">Positive page length.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    /// <param name="minusOneLabel">Optional negative connected label in odd dimension.</param>
    public SpinVectorExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32,
        int maximumTerms = 100_000, string? minusOneLabel = null)
    {
        var window = new PageWindow(offset, limit);
        var e = Expression(characterId, classId, maximumTerms, minusOneLabel);
        return new(e.Character, e.Class, e.PlusOneLabel, e.MinusOneLabel, window.Read(e.Terms));
    }

    /// <summary>Resolves an immutable point on the selected row and class with canonical orbit starts.</summary>
    /// <param name="characterId">Native vector row ID.</param>
    /// <param name="classId">Native class ID.</param>
    /// <param name="fieldSize">Odd prime power in this branch with characteristic at most 2⁵³ − 1.</param>
    /// <param name="character">Canonical character starts in input order.</param>
    /// <param name="classCoordinates">Canonical class starts in reference order.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    /// <param name="minusOneLabel">Optional negative connected label in odd dimension.</param>
    public SpinVectorPoint Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyList<BigInteger>? character = null, IReadOnlyList<BigInteger>? classCoordinates = null,
        int maximumTerms = 100_000, string? minusOneLabel = null) =>
        Expression(characterId, classId, maximumTerms, minusOneLabel).Representative(fieldSize, character, classCoordinates);

    /// <summary>Resolves the supplied starts and evaluates the selected vector restriction exactly.</summary>
    /// <param name="characterId">Native vector row ID.</param>
    /// <param name="classId">Native class ID.</param>
    /// <param name="fieldSize">Odd prime power in this branch with characteristic at most 2⁵³ − 1.</param>
    /// <param name="character">Canonical character starts in input order.</param>
    /// <param name="classCoordinates">Canonical class starts in reference order.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    /// <param name="minusOneLabel">Optional negative connected label in odd dimension.</param>
    public SpinVectorValue Specialize(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyList<BigInteger>? character = null, IReadOnlyList<BigInteger>? classCoordinates = null,
        int maximumTerms = 100_000, string? minusOneLabel = null) =>
        Expression(characterId, classId, maximumTerms, minusOneLabel).Specialize(fieldSize, character, classCoordinates);

    /// <summary>Replays a marked point on a selector for the same dimension, form, field branch and finite image.</summary>
    public SpinVectorValue Specialize(SpinVectorPoint point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.CharacterId, point.ClassId, maximumTerms, point.RequestedLabel).Specialize(point);
    }
}

/// <summary>One window of an ordered Spin expression on the chosen SO columns.</summary>
/// <param name="Character">Individual vector-source row.</param>
/// <param name="Class">Signed image class and lift orbit.</param>
/// <param name="PlusOneLabel">Connected positive SO label, if occupied.</param>
/// <param name="MinusOneLabel">Connected negative SO label, if occupied.</param>
/// <param name="Terms">Window in affine term order.</param>
public sealed record SpinVectorExpressionPage(SpinCharacterFamily Character, SpinClassFamily Class,
    string? PlusOneLabel, string? MinusOneLabel, OrdinaryPage<SpinVectorTerm> Terms)
{
    /// <summary>Generic degree of the row, independent of the page.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

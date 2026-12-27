using System.Numerics;

namespace Chevie;

/// <summary>One window in a symbolic Gauss case, with the full field condition.</summary>
/// <param name="FieldResidue">q modulo four, or null for an unconditional sum on this branch.</param>
/// <param name="Alternatives">Allowed pairs of prime and extension residues modulo four.</param>
/// <param name="Terms">The requested summands in divisor order, including zero Fourier weights.</param>
public sealed record DeterminantCasePage(int? FieldResidue, IReadOnlyList<GaussResidue> Alternatives,
    OrdinaryPage<DeterminantTerm> Terms)
{
    /// <summary>Tests the Gauss condition at q = p^f. Check the enclosing field branch separately.</summary>
    public bool Admits(BigInteger fieldSize) =>
        DeterminantCase.Matches(PrimePower.Validate(fieldSize), FieldResidue, Alternatives);
}

/// <summary>One term window applied independently to every Gauss case of a marked determinant pair.</summary>
/// <remarks>The branch, marks and common central factor apply to every page, including an empty page.</remarks>
public sealed class DeterminantExpressionPage
{
    /// <summary>Admissible fields and central presentation.</summary>
    public TypeAFieldBranch Branch { get; }
    /// <summary>Selected character ID, orbit profile and constituent index.</summary>
    public DeterminantCharacterFamily Character { get; }
    /// <summary>Selected class ID, orbit profile, lifting obstruction and determinant mark.</summary>
    public DeterminantClassFamily Class { get; }
    /// <summary>Degree of the individual constituent.</summary>
    public LaurentPolynomial Degree => Character.Degree;
    /// <summary>Class origin modulo the full scalar stabilizer order.</summary>
    public int OriginPower { get; }
    /// <summary>Square class of the absolute-trace scale.</summary>
    public int AdditiveCharacterSquareClass { get; }
    /// <summary>Scalar and torus factor multiplying the sum across pages.</summary>
    public DeterminantCentralFactor CentralFactor { get; }
    /// <summary>Ordered, disjoint Gauss cases with their own continuation offsets.</summary>
    public IReadOnlyList<DeterminantCasePage> Cases { get; }

    internal DeterminantExpressionPage(DeterminantExpression expression, PageWindow window)
    {
        Branch = expression.Branch;
        Character = expression.Character;
        Class = expression.Class;
        OriginPower = expression.OriginPower;
        AdditiveCharacterSquareClass = expression.AdditiveCharacterSquareClass;
        CentralFactor = expression.CentralFactor;
        Cases = Array.AsReadOnly(expression.Cases.Select(c =>
            new DeterminantCasePage(c.FieldResidue, c.Alternatives, window.Read(c.Terms))).ToArray());
    }
}

/// <summary>Optional central inputs for one marked determinant specialization.</summary>
/// <param name="Weight">Integral character weight in the supplied central basis. Defaults to zero.</param>
/// <param name="Extension">Compatible scalar extension index. Defaults to the first compatible index.</param>
/// <param name="Torus">Class torus point in rational turns in the supplied central basis.</param>
/// <param name="Digits">Alternative Smith digits for that point. Omission of both selects zero digits.</param>
public sealed record DeterminantCentralCoordinates(IReadOnlyList<BigInteger>? Weight = null, int? Extension = null,
    IReadOnlyList<Rational>? Torus = null, IReadOnlyList<BigInteger>? Digits = null);

public sealed partial class DeterminantFamilySelector
{
    /// <summary>Reads a zero-based window in each ordered sum for a pair of family IDs.</summary>
    /// <param name="characterId">Character ID, including its constituent index.</param>
    /// <param name="classId">Class ID, including the obstruction and determinant mark.</param>
    /// <param name="offset">First term index, or the previous page's next offset.</param>
    /// <param name="limit">Maximum number of terms per case. Must be positive.</param>
    /// <param name="originPower">Determinant exponent of the class origin.</param>
    /// <param name="additiveCharacterSquareClass">Absolute-trace scale, +1 or −1. Use +1 in characteristic two.</param>
    /// <param name="maximumTerms">Expansion budget for the whole expression, independent of the window.</param>
    public DeterminantExpressionPage ExpressionPage(string characterId, string classId,
        int offset = 0, int limit = 32, int originPower = 0, int additiveCharacterSquareClass = 1,
        int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        return new(Expression(characterId, classId, originPower, additiveCharacterSquareClass, maximumTerms), window);
    }

    /// <summary>Evaluates the entire marked expression directly from compressed cyclic starts.</summary>
    /// <param name="characterId">Selected row, including the constituent index.</param>
    /// <param name="classId">Selected column, including the obstruction and determinant mark.</param>
    /// <param name="fieldSize">Prime power q on this branch.</param>
    /// <param name="character">One cyclic start per compressed dual slot in order.</param>
    /// <param name="classCoordinates">One cyclic start per compressed class slot in order.</param>
    /// <param name="central">Optional weight, scalar extension and class point in turns or Smith digits.</param>
    /// <param name="originPower">Determinant exponent of the class origin.</param>
    /// <param name="additiveCharacterSquareClass">Absolute-trace scale, +1 or −1. Use +1 in characteristic two.</param>
    /// <param name="maximumTerms">Expansion budget for the whole expression.</param>
    /// <exception cref="ArgumentException">A family, field, mark or central coordinate is incompatible.</exception>
    public DeterminantValue Specialize(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyList<BigInteger> character, IReadOnlyList<BigInteger> classCoordinates,
        DeterminantCentralCoordinates? central = null, int originPower = 0, int additiveCharacterSquareClass = 1,
        int maximumTerms = 100_000)
    {
        if (central is { Torus: not null, Digits: not null })
            throw new ArgumentException("Choose either torus turns or Smith digits.", nameof(central));
        var expression = Expression(characterId, classId, originPower, additiveCharacterSquareClass, maximumTerms);
        var field = At(fieldSize);
        var row = field.Character(characterId, character, central?.Weight, central?.Extension);
        var torus = central?.Digits is { } digits
            ? field.TorusPoint(expression.Class.Obstruction, digits) : central?.Torus;
        var column = field.Class(classId, classCoordinates, torus);
        return expression.Specialize(row, column);
    }
}

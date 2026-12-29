using System.Numerics;

namespace Chevie;

/// <summary>A signed Jordan projection in SO over an odd field, with one proper orientation.</summary>
/// <remarks>A free primary declares a distinct full reciprocal orbit. Supply its phase to
/// <see cref="Specialize"/> to check existence at a field. A projection lifts to rational
/// Spin points precisely when <see cref="SpinorNorm"/> is +1.</remarks>
public sealed class SpinVectorClass
{
    private readonly Lazy<LaurentPolynomial> centralizer;
    private readonly Lazy<SpinClassFiber> fiber;
    internal SpinField Field { get; }

    /// <summary>Odd field size modulo eight.</summary>
    public int QMod8 => Field.QMod8;
    /// <summary>Dimension of the orthogonal vector representation, at least three.</summary>
    public int Dimension { get; }
    /// <summary>+1 for split or odd dimension, −1 for nonsplit even dimension.</summary>
    public int WittSign { get; }
    /// <summary>Determinant square class of the ambient quadratic form in the signed frame.</summary>
    public int DeterminantSign { get; }
    /// <summary>Spinor norm of the projected element, independent of the transporter mark.</summary>
    public int SpinorNorm { get; }
    /// <summary>Chosen proper frame, unique when a fixed space has an odd chain.</summary>
    public SOOrientation Orientation { get; }
    /// <summary>Immutable primary list in input order.</summary>
    public IReadOnlyList<SpinVectorPrimary> Primary { get; }
    /// <summary>Fixed primary at +1, if present.</summary>
    public SpinFixedPrimary? Positive { get; }
    /// <summary>Fixed primary at −1, if present.</summary>
    public SpinFixedPrimary? Negative { get; }
    /// <summary>Symbolic order of the centralizer in SO before lifting.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;

    /// <summary>Validates the fixed forms and derives the dimension, form and spinor norm.</summary>
    /// <param name="qMod8">1, 3, 5 or 7.</param>
    /// <param name="primary">One block per fixed eigenvalue or distinct reciprocal orbit.</param>
    /// <param name="orientation">Use Even or Odd exactly when neither fixed space has an odd chain.</param>
    public SpinVectorClass(int qMod8, IReadOnlyList<SpinVectorPrimary> primary, SOOrientation orientation = SOOrientation.Unique)
    {
        Field = new(qMod8);
        ArgumentNullException.ThrowIfNull(primary);
        var blocks = primary.ToArray();
        var dimension = 0;
        var determinant = 1;
        var spinor = 1;
        foreach (var block in blocks)
        {
            ArgumentNullException.ThrowIfNull(block, nameof(primary));
            if (block is SpinFixedPrimary fixedBlock)
            {
                if (fixedBlock.Eigenvalue == 1 && Positive == null) Positive = fixedBlock;
                else if (fixedBlock.Eigenvalue == -1 && Negative == null) Negative = fixedBlock;
                else throw new ArgumentException("Combine all chains at each fixed eigenvalue.", nameof(primary));
                dimension = checked(dimension + fixedBlock.Dimension);
                determinant *= fixedBlock.DeterminantSign;
                if (fixedBlock.Eigenvalue == -1) spinor *= fixedBlock.DeterminantSign;
            }
            else
            {
                var free = (SpinFreePrimary)block;
                dimension = checked(dimension + 2 * free.Block.Degree * free.Block.Multiplicity);
                spinor *= free.SpinorContribution;
            }
        }
        if (dimension < 3) throw new ArgumentException("The vector dimension must be at least three.", nameof(primary));
        var freeBlocks = blocks.OfType<SpinFreePrimary>().ToArray();
        determinant *= FreeDeterminant(freeBlocks, Field);
        var unique = HasOddChain(Positive, Negative);
        if (unique ? orientation != SOOrientation.Unique : orientation is not (SOOrientation.Even or SOOrientation.Odd))
            throw new ArgumentException("Choose a proper frame exactly when no fixed space has an odd chain.", nameof(orientation));
        (Dimension, DeterminantSign, SpinorNorm, Orientation) = (dimension, determinant, spinor, orientation);
        WittSign = dimension % 2 == 0 ? determinant * Field.MinusPower(dimension / 2) : 1;
        Primary = Array.AsReadOnly(blocks);
        centralizer = new(() =>
        {
            var order = blocks.Aggregate(LaurentPolynomial.One, (product, block) => product * block.Order(Field));
            // A reflection in an odd chain gives the determinant index two.
            return unique ? order * new Rational(1, 2) : order;
        });
        fiber = new(() => new SpinClassFiber(this));
    }

    internal static bool HasOddChain(SpinFixedPrimary? plus, SpinFixedPrimary? minus) =>
        plus is { Signs.Count: > 0 } || minus is { Signs.Count: > 0 };

    internal static int FreeDeterminant(SpinFreePrimary[] free, SpinField field)
    {
        var rank = free.Sum(b => checked(b.Block.Degree * b.Block.Multiplicity));
        return field.MinusPower(rank) * ReciprocalSupply.ProfileWittSign(free.Select(b => b.Block));
    }

    /// <summary>Resolves Spin conjugacy above this SO class without translating its vector projection.</summary>
    /// <exception cref="InvalidOperationException">A nonsquare spinor norm lies outside the image Ω.</exception>
    public SpinClassFiber LiftFiber() => SpinorNorm == 1 ? fiber.Value :
        throw new InvalidOperationException("A nonsquare spinor norm has no rational Spin lift.");

    /// <summary>Checks signed returns, disjointness and quadratic marks at supplied eigenvalue turns.</summary>
    /// <param name="fieldSize">Odd prime power on this branch, characteristic at most 2⁵³ − 1.</param>
    /// <param name="freePhases">One turn per free primary in input order, including any order-four pair.</param>
    public SpinVectorRepresentative Specialize(BigInteger fieldSize, IReadOnlyList<Rational> freePhases)
    {
        ArgumentNullException.ThrowIfNull(freePhases);
        Field.Check(fieldSize, native: true);
        return new(this, fieldSize, freePhases.ToArray(), null);
    }
}

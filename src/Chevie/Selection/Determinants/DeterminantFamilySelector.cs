using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens the character and class catalogs on one branch from <see cref="TypeABranches(TypeAGroup,int)"/>
    /// or the corresponding central presentation overload.</summary>
    /// <param name="branch">Attainable field condition and fixed central data.</param>
    /// <returns>Symbolic families in compressed profile and mark order.</returns>
    public static DeterminantFamilySelector TypeA(TypeAFieldBranch branch) =>
        new(branch ?? throw new ArgumentNullException(nameof(branch)));
}

/// <summary>Ordinary character and conjugacy class families of a type A determinant branch.</summary>
/// <remarks>Pages share the visited prefix of compressed orbit profiles. Counts are symbolic in q.
/// A family can be empty at particular field sizes, even if its distinct orbit requirements are met.</remarks>
public sealed partial class DeterminantFamilySelector
{
    private readonly FamilyStream<DeterminantCharacterFamily> rows;
    private readonly FamilyStream<DeterminantClassFamily> columns;
    private readonly LaurentPolynomial period;
    private readonly LaurentPolynomial centralOrder;
    private readonly LastExpression<(string Row, string Column, int Origin, int Square, int Budget),
        DeterminantExpression> previous = new();

    /// <summary>Field, form, kernel and central action common to both sides.</summary>
    public TypeAFieldBranch Branch { get; }

    /// <summary>Order of the selected rational group, including the center quotient for PSL and PSU.</summary>
    public LaurentPolynomial GroupOrder { get; }

    internal DeterminantFamilySelector(TypeAFieldBranch branch)
    {
        Branch = branch;
        period = LaurentPolynomial.Variable - branch.Step;
        centralOrder = TypeAPresentation.CentralOrder(branch.Frobenius);
        var full = TypeAJordanData.GroupOrder(branch.Dimension, branch.Step == -1);
        GroupOrder = full.DivideExact(period) * centralOrder * new Rational(1, branch.IsImage ? branch.ScalarIndex : 1);
        var spectra = new FamilyStream<DeterminantSpectrum>(DeterminantSpectrum.Profiles(branch));
        rows = new(Rows(spectra.Replay()));
        columns = new(Columns(spectra.Replay()));
    }

    /// <summary>Pages through dual profiles and their ordered constituents from a zero-based offset.</summary>
    public OrdinaryPage<DeterminantCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static row => row);

    /// <summary>Pages through class profiles, obstruction cosets and determinant marks from a zero-based offset.</summary>
    public OrdinaryPage<DeterminantClassFamily> Classes(int offset = 0, int limit = 32) =>
        columns.Page(offset, limit, static column => column);

    /// <summary>Constructs the symbolic value of one ordered constituent on a marked class family.</summary>
    /// <param name="characterId">Character family identifier, including the constituent index.</param>
    /// <param name="classId">Class family identifier, including the obstruction and determinant mark.</param>
    /// <param name="originPower">Determinant exponent of the class origin, reduced modulo the full scalar stabilizer order.</param>
    /// <param name="additiveCharacterSquareClass">Square class of the absolute-trace scale, +1 or −1. Use +1 in characteristic two.</param>
    /// <param name="maximumTerms">Positive expansion budget for the full character and ordered trace sums.</param>
    /// <exception cref="ArgumentException">A family or mark is invalid for this branch.</exception>
    /// <exception cref="InvalidOperationException">The requested expansion exceeds the term budget.</exception>
    public DeterminantExpression Expression(string characterId, string classId, int originPower = 0,
        int additiveCharacterSquareClass = 1, int maximumTerms = 100_000) =>
        previous.Get((characterId, classId, originPower, additiveCharacterSquareClass, maximumTerms),
            () => new(Branch, CharacterFamily(characterId), ClassFamily(classId), originPower,
                additiveCharacterSquareClass, maximumTerms));

    /// <summary>Opens the marked representatives of this catalog at an admissible prime power q.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The size is outside the selected field branch.</exception>
    public DeterminantField At(BigInteger fieldSize)
    {
        CheckField(fieldSize);
        return new(this, fieldSize);
    }

    internal IEnumerable<DeterminantCharacterFamily> CharacterFamilies => rows.Replay();
    internal IEnumerable<DeterminantClassFamily> ClassFamilies => columns.Replay();

    internal DeterminantCharacterFamily CharacterFamily(string id) =>
        rows.Lookup(id, Branch.Id + "/character/", static r => r.Id);

    internal DeterminantClassFamily ClassFamily(string id) =>
        columns.Lookup(id, Branch.Id + "/class/", static c => c.Id);

    private void CheckField(BigInteger fieldSize)
    {
        if (!Branch.Admits(fieldSize))
            throw new ArgumentOutOfRangeException(nameof(fieldSize), "Field size is outside the selected determinant branch.");
    }

    /// <summary>Counts distinct family members at an admissible prime power of arbitrary size.</summary>
    /// <param name="id">A character or class identifier from this selector.</param>
    /// <param name="fieldSize">Field size q. The unitary determinant period is q + 1.</param>
    /// <returns>The exact count, including zero for insufficient orbit supply.</returns>
    /// <exception cref="ArgumentException">The identifier is unknown or belongs to another branch.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The size is outside the selected prime-power branch.</exception>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        DeterminantFamily family = id.StartsWith(Branch.Id + "/character/", StringComparison.Ordinal)
            ? CharacterFamily(id) : ClassFamily(id);
        CheckField(fieldSize);
        return Count(family, fieldSize);
    }

    internal static BigInteger Count(DeterminantFamily family, BigInteger fieldSize) =>
        FamilyCount.Evaluate(fieldSize, family.Multiplicity, family.Capacities.Select(c => (c.Required, c.Available)));

    // IntermediateCatalog.ts and selection/type-a/Catalog.ts (MIT, see PROVENANCE.md).
    private IEnumerable<DeterminantCharacterFamily> Rows(IEnumerable<DeterminantSpectrum> spectra)
    {
        var position = 0;
        foreach (var spectrum in spectra)
        {
            // For PSL/PSU take scalar-trivial adjoint lifts (residue zero).
            // Exactly D/h such lifts give the same special restriction with h constituents.
            var counts = spectrum.Counts;
            var count = LaurentPolynomial.Zero;
            var divisor = Branch.IsImage ? Branch.ScalarIndex : Branch.ScalarKernel;
            for (var i = 0; i < counts.Length; i += divisor) count += counts[i];
            if (count.IsZero) continue;
            var order = (int)BigInteger.GreatestCommonDivisor(Branch.DeterminantIndex, spectrum.Order);
            var multiplicity = (count * centralOrder).DivideExact(period) * Branch.ScalarKernel * order;
            var expanded = spectrum.Slots.SelectMany(s => Enumerable.Repeat((s.Period, s.Partition), s.Copies));
            var degree = TypeACharacterExpansion.CharacterDegree(Branch.Dimension, Branch.Step == -1, expanded)
                * new Rational(1, order);
            var profile = new DeterminantProfile(Branch, spectrum, row: true);
            for (var index = 0; index < order; index++)
                yield return new(profile, position++, index, order, multiplicity, degree);
        }
    }

    private IEnumerable<DeterminantClassFamily> Columns(IEnumerable<DeterminantSpectrum> spectra)
    {
        var position = 0;
        var d = Branch.ScalarIndex;
        var g = Branch.ObstructionCount;
        foreach (var spectrum in spectra)
        {
            var marks = Branch.DeterminantIndex;
            var full = LaurentPolynomial.One;
            foreach (var slot in spectrum.Slots)
            {
                foreach (var size in slot.Partition) marks = (int)BigInteger.GreatestCommonDivisor(marks, size);
                var unitary = Branch.Step == -1 && slot.Period % 2 != 0;
                full *= TypeAJordanData.PrimaryCentralizer(slot.Partition, slot.Period, unitary).Pow(slot.Copies);
            }
            // In a projective image the scalar orbit has D/h special classes.
            // Both the centralizer and the family count acquire the factor h/D.
            var stabilizer = Branch.IsImage ? spectrum.Order
                : (int)BigInteger.GreatestCommonDivisor(Branch.ScalarKernel, spectrum.Order);
            var scale = new Rational(stabilizer, Branch.IsImage ? d : 1);
            var centralizer = full.DivideExact(period) * centralOrder * marks * scale;
            var profile = new DeterminantProfile(Branch, spectrum, row: false);
            for (var obstruction = 0; obstruction < g; obstruction++)
            {
                var exponent = Branch.Dimension / Branch.KernelOrder * obstruction;
                var count = spectrum.Counts[exponent % d];
                if (count.IsZero) continue;
                var multiplicity = (count * centralOrder).DivideExact(period) * new Rational(d, g) * scale;
                for (var power = 0; power < marks; power++)
                    yield return new(profile, position++, obstruction, exponent, marks, power, stabilizer,
                        multiplicity, centralizer);
            }
        }
    }
}

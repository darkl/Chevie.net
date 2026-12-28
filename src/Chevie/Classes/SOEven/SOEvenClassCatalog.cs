namespace Chevie;

/// <summary>Ordered rational Jordan families for the split and nonsplit even SO vector groups at odd q.</summary>
/// <remarks>This catalog supplies class labels and torus transport. SOEvenCharacterCatalog
/// selects ordinary rows and evaluates them on these marked classes.</remarks>
public sealed class SOEvenClassCatalog
{
    private readonly FamilyStream<SOEvenJordanClass> classes;
    private readonly Lazy<LaurentPolynomial> order;
    /// <summary>Even defining dimension, at least four.</summary>
    public int Dimension { get; }
    /// <summary>+1 for split or −1 for nonsplit.</summary>
    public int WittSign { get; }
    /// <summary>Whether the catalog accepts only semisimple classes.</summary>
    public bool SemisimpleOnly { get; }
    /// <summary>Order of the rational SO vector group as a polynomial in q.</summary>
    public LaurentPolynomial GroupOrder => order.Value;

    /// <summary>Opens a lazy catalog in its canonical vector frame.</summary>
    /// <param name="dimension">Even vector dimension, at least four.</param>
    /// <param name="wittSign">+1 for split or −1 for nonsplit.</param>
    /// <param name="semisimpleOnly">Restrict every Jordan partition to ones.</param>
    public SOEvenClassCatalog(int dimension, int wittSign = 1, bool semisimpleOnly = false)
    {
        SOEvenJordanClass.ValidateGroup(dimension, wittSign);
        (Dimension, WittSign, SemisimpleOnly) = (dimension, wittSign, semisimpleOnly);
        order = new(() => OrthogonalBlockChoice.FactorOrder(dimension / 2, wittSign));
        classes = new(Enumerate());
    }

    /// <summary>Lists class families from a zero-based offset with a positive page size.</summary>
    public OrdinaryPage<SOEvenJordanClass> Classes(int offset = 0, int limit = 32) =>
        classes.Page(offset, limit, static c => c);

    /// <summary>Normalizes one supplied marked profile in this catalog.</summary>
    /// <param name="primary">Partitions on distinct reciprocal trace orbits.</param>
    /// <param name="positive">Connected label on the +1 space, or null if absent.</param>
    /// <param name="negative">Connected label on the −1 space, or null if absent.</param>
    /// <param name="orientation">Required without fixed spaces. Otherwise it must agree with the connected labels.</param>
    /// <returns>The canonical tuple and every simultaneously equivalent tuple of this proper SO class.</returns>
    public SOEvenJordanClass ClassInfo(SpPrimary[] primary, SOEvenBlock? positive = null,
        SOEvenBlock? negative = null, SOOrientation? orientation = null)
    {
        var value = new SOEvenJordanClass(Dimension, WittSign, primary, positive, negative, orientation);
        if (SemisimpleOnly && !value.IsSemisimple)
            throw new ArgumentException("The semisimple catalog requires identity unipotence.");
        return value;
    }

    /// <summary>Forms a symbolic Deligne–Lusztig value with its determinant-one transport.</summary>
    /// <param name="word">A zero-based type D Weyl word in the C# fork order.</param>
    /// <param name="label">A class with the catalog's dimension and Witt form.</param>
    /// <param name="characters">One character name per signed torus cycle.</param>
    /// <param name="maximumTerms">Positive limit on distinct marked points.</param>
    /// <exception cref="ArgumentException">The class is outside this dimension, form or scope.</exception>
    /// <exception cref="InvalidOperationException">The sum exceeds the point budget.</exception>
    public SOEvenDeligneLusztigExpression Expression(IReadOnlyList<int> word, SOEvenJordanClass label,
        IReadOnlyList<string> characters, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        if (label.Dimension != Dimension || label.WittSign != WittSign || SemisimpleOnly && !label.IsSemisimple)
            throw new ArgumentException("The class must belong to this dimension, Witt form and catalog scope.", nameof(label));
        return new(label, word, characters, maximumTerms);
    }

    internal IEnumerable<SOEvenJordanClass> Replay() => classes.Replay();

    private IEnumerable<SOEvenJordanClass> Enumerate()
    {
        var choices = new Dictionary<int, SOEvenBlock?[]> { [0] = [null] };
        var rank = Dimension / 2;
        for (var i = 0; i <= rank; i++)
        foreach (var plus in Blocks(i))
        for (var j = 0; j <= rank - i; j++)
        foreach (var minus in Blocks(j))
        foreach (var primary in PrimaryProfiles.Enumerate(rank - i - j, true, static (d, s, p) => new SpPrimary(d, s, p)))
        {
            if (SemisimpleOnly && primary.Any(p => p.Partition[0] != 1)) continue;
            if (SOEvenJordanClass.WittSignOf(primary, plus, minus) != WittSign) continue;
            if (SOEvenJordanClass.HasOddPart(plus) || SOEvenJordanClass.HasOddPart(minus))
                yield return new(Dimension, WittSign, primary, plus, minus);
            else
            {
                if (plus == null && minus == null)
                {
                    yield return new(Dimension, WittSign, primary, orientation: SOOrientation.Even);
                    yield return new(Dimension, WittSign, primary, orientation: SOOrientation.Odd);
                }
                else
                {
                    yield return new(Dimension, WittSign, primary, plus, minus);
                    yield return new(Dimension, WittSign, primary, minus != null ? plus : plus!.At(1), minus?.At(1));
                }
            }
        }

        SOEvenBlock?[] Blocks(int r)
        {
            if (!choices.TryGetValue(r, out var blocks))
                choices[r] = blocks = new[] { 1, -1 }.SelectMany(w => OrthogonalBlockChoice.Enumerate(r, w))
                    .Where(c => !SemisimpleOnly || c.Identity).Select(c => new SOEvenBlock(c)).ToArray();
            return blocks;
        }
    }
}

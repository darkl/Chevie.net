using System.Numerics;
using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

// EvenOrthogonalJordanLabels.ts and OrthogonalJordanData.ts (MIT, see PROVENANCE.md).
/// <summary>A marked rational Jordan class of SO±(2n, q) in odd characteristic.</summary>
public sealed class SOEvenJordanClass
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };
    private readonly Lazy<ReciprocalProfile> profile;
    internal ReciprocalProfile Profile => profile.Value;
    private readonly Lazy<LaurentPolynomial> centralizer;
    private readonly Lazy<LaurentPolynomial> connected;
    private readonly Lazy<LaurentPolynomial> size;

    /// <summary>Even vector dimension, at least four.</summary>
    public int Dimension { get; }
    /// <summary>Ambient Witt sign +1 for split or −1 for nonsplit.</summary>
    public int WittSign { get; }
    /// <summary>Sorted free primary factors with the names x1, x2, …</summary>
    public IReadOnlyList<(string Orbit, SpPrimary Block)> Primary { get; }
    /// <summary>Canonical connected label at +1 when the space is occupied.</summary>
    public SOEvenBlock? Positive { get; }
    /// <summary>Canonical connected label at −1 when the space is occupied.</summary>
    public SOEvenBlock? Negative { get; }
    /// <summary>SO orientation. Labels determine it when a fixed space is occupied.</summary>
    public SOOrientation Orientation { get; }
    /// <summary>All connected label tuples representing this same proper SO class.</summary>
    public IReadOnlyList<(string? PlusOne, string? MinusOne)> ConnectedLabels { get; }
    /// <summary>Exact canonical profile key, including the SO orientation.</summary>
    public string Name { get; }
    /// <summary>Full isometry-orbit key, forgetting the SO orientation.</summary>
    public string OrthogonalName { get; }
    /// <summary>One or two rational components of the semisimple centralizer.</summary>
    public int ComponentGroupOrder { get; }
    /// <summary>Number of those components stabilizing the connected unipotent tuple.</summary>
    public int ComponentStabilizerOrder { get; }
    /// <summary>Whether all primary Jordan partitions consist of ones.</summary>
    public bool IsSemisimple { get; }
    /// <summary>Required and available distinct reciprocal trace orbits.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => Profile.Supply.Capacities;
    /// <summary>Number of classes in this marked family as a polynomial in q.</summary>
    public LaurentPolynomial ClassMultiplicity => Profile.Supply.Multiplicity.Value;
    /// <summary>Order of the identity component of the semisimple centralizer.</summary>
    public LaurentPolynomial ConnectedOrder => connected.Value;
    /// <summary>Full rational centralizer order of the marked mixed class.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of one rational SO class.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    /// <summary>Copies the profile and checks its dimension, form and connected-label orientation.</summary>
    /// <param name="dimension">Even dimension 2n, at least four.</param>
    /// <param name="wittSign">+1 for split, −1 for nonsplit.</param>
    /// <param name="primary">One partition per distinct free reciprocal orbit.</param>
    /// <param name="positive">Connected label on the +1 space, or null when absent.</param>
    /// <param name="negative">Connected label on the −1 space, or null when absent.</param>
    /// <param name="orientation">Required when both fixed spaces are absent. Otherwise it must agree with their labels.</param>
    /// <exception cref="ArgumentException">The dimensions, Witt signs or orientation are inconsistent.</exception>
    public SOEvenJordanClass(int dimension, int wittSign, SpPrimary[] primary,
        SOEvenBlock? positive = null, SOEvenBlock? negative = null, SOOrientation? orientation = null)
        : this(dimension, wittSign, primary, positive, negative, orientation, preserveOrder: false) { }

    // Spin restrictions retain the supplied order of the signed cycles.
    internal SOEvenJordanClass(int dimension, int wittSign, SpPrimary[] primary,
        SOEvenBlock? positive, SOEvenBlock? negative, SOOrientation? orientation, bool preserveOrder)
    {
        ValidateGroup(dimension, wittSign);
        ArgumentNullException.ThrowIfNull(primary);
        if (orientation is { } o && !Enum.IsDefined(o)) throw new ArgumentOutOfRangeException(nameof(orientation));
        long rank = (long)(positive?.Rank ?? 0) + (negative?.Rank ?? 0);
        foreach (var p in primary)
        {
            ArgumentNullException.ThrowIfNull(p, nameof(primary));
            rank = checked(rank + (long)p.Degree * p.Multiplicity);
        }
        if (rank != dimension / 2) throw new ArgumentException("The primary spaces must fill the defining rank.");
        if (WittSignOf(primary, positive, negative) != wittSign) throw new ArgumentException("The local Witt signs must multiply to the ambient form.");
        Dimension = dimension;
        WittSign = wittSign;
        var blocks = preserveOrder ? primary.ToArray() :
            primary.Order(Comparer<SpPrimary>.Create(SpPrimary.Compare)).ToArray();
        Primary = Array.AsReadOnly(blocks.Select((p, i) => (OrdinaryCharacterSelector.Name('x', i), p)).ToArray());
        profile = new(() => new ReciprocalProfile(blocks, 'x'));
        if (positive == null && negative == null)
        {
            if (orientation is not (SOOrientation.Even or SOOrientation.Odd))
                throw new ArgumentException("Choose even or odd orientation for a spectrum without fixed spaces.", nameof(orientation));
            Orientation = orientation.Value;
        }
        else if (HasOddPart(positive) || HasOddPart(negative)) Orientation = SOOrientation.Unique;
        else
            Orientation = IsSecond(positive) ^ IsSecond(negative) ? SOOrientation.Odd : SOOrientation.Even;
        if (orientation != null && orientation != Orientation)
            throw new ArgumentException("The orientation must agree with the connected labels.", nameof(orientation));

        var first = 0;
        var second = 0;
        if (Orientation == SOOrientation.Odd)
        {
            if (negative != null) second = 1;
            else if (positive != null) first = 1;
        }
        var labels = new List<(string?, string?)> { (positive?.Labels[first], negative?.Labels[second]) };
        if (positive != null && negative != null && (positive.Labels.Count == 2 || negative.Labels.Count == 2))
            labels.Add((positive.Labels[positive.Labels.Count - 1 - first], negative.Labels[negative.Labels.Count - 1 - second]));
        ConnectedLabels = Array.AsReadOnly(labels.ToArray());
        Positive = positive?.At(first);
        Negative = negative?.At(second);
        ComponentGroupOrder = positive != null && negative != null ? 2 : 1;
        ComponentStabilizerOrder = ComponentGroupOrder == 2 && labels.Count == 1 ? 2 : 1;
        IsSemisimple = (positive?.Choice.Identity ?? true) && (negative?.Choice.Identity ?? true) && blocks.All(p => p.Partition[0] == 1);
        Name = ProfileKey(blocks, Positive, Negative, Orientation);
        OrthogonalName = ProfileKey(blocks, positive?.At(0), negative?.At(0), null);
        connected = new(() => Order(blocks, semisimple: true));
        centralizer = new(() => ComponentStabilizerOrder * Order(blocks, semisimple: false));
        size = new(() => OrthogonalBlockChoice.FactorOrder(dimension / 2, wittSign).DivideExact(CentralizerOrder));

        LaurentPolynomial Order(SpPrimary[] parts, bool semisimple) =>
            OrthogonalBlockChoice.FixedCentralizer(new[] { Positive?.Choice, Negative?.Choice }.OfType<OrthogonalBlockChoice>(),
                parts, semisimple);
    }

    internal static int WittSignOf(IReadOnlyList<SpPrimary> primary, SOEvenBlock? plus, SOEvenBlock? minus) =>
        ReciprocalSupply.ProfileWittSign(primary, (plus?.WittSign ?? 1) * (minus?.WittSign ?? 1));

    /// <summary>Conjugates by a determinant −1 isometry in the canonical paired frame.</summary>
    /// <remarks>A unique orientation is fixed. Otherwise the result is the other proper
    /// SO class in the same full isometry orbit, with the connected labels transported.</remarks>
    public SOEvenJordanClass OppositeOrientation()
    {
        if (Orientation == SOOrientation.Unique) return this;
        var primary = Primary.Select(p => p.Block).ToArray();
        if (Positive == null && Negative == null)
            return new(Dimension, WittSign, primary, orientation: Orientation == SOOrientation.Even ? SOOrientation.Odd : SOOrientation.Even);
        var plus = Positive;
        var minus = Negative;
        if (minus != null) minus = minus.At(minus.UnipotentLabel == minus.Labels[0] ? 1 : 0);
        else plus = plus!.At(plus.UnipotentLabel == plus.Labels[0] ? 1 : 0);
        return new(Dimension, WittSign, primary, plus, minus);
    }

    // The full isometry orbit always starts with the even frame when it splits.
    internal (SOEvenJordanClass First, SOEvenJordanClass? Second) OrderedFrames() => Orientation switch
    {
        SOOrientation.Unique => (this, null),
        SOOrientation.Even => (this, OppositeOrientation()),
        _ => (OppositeOrientation(), this)
    };

    /// <summary>Counts classes at an odd prime power, returning zero for insufficient orbit supply.</summary>
    /// <param name="fieldSize">An odd prime power of arbitrary precision.</param>
    /// <exception cref="ArgumentOutOfRangeException">The size is not an odd prime power.</exception>
    public BigInteger Multiplicity(BigInteger fieldSize)
    {
        ReciprocalFamilySelector.ValidateField(fieldSize);
        return FamilyCount.Evaluate(fieldSize, ClassMultiplicity, OrbitCapacities.Select(c => (c.Required, c.Available)));
    }

    internal static bool HasOddPart(SOEvenBlock? block) => block?.Partition.Any(p => p % 2 == 1) ?? false;
    private static bool IsSecond(SOEvenBlock? b) => b?.Labels.Count == 2 && b.UnipotentLabel == b.Labels[1];

    internal static void ValidateGroup(int dimension, int witt)
    {
        if (dimension < 4 || dimension % 2 != 0) throw new ArgumentOutOfRangeException(nameof(dimension));
        if (witt is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(witt));
    }

    private static string ProfileKey(SpPrimary[] primary, SOEvenBlock? plus, SOEvenBlock? minus, SOOrientation? orientation)
    {
        var profile = new Dictionary<string, object> { ["primary"] = primary.Select(p =>
            new { degree = p.Degree, sign = p.Sign, partition = p.Partition }).ToArray() };
        if (plus != null) profile["plusOne"] = Block(plus);
        if (minus != null) profile["minusOne"] = Block(minus);
        if (orientation != null) profile["orientation"] = orientation.ToString()!.ToLowerInvariant();
        return JsonSerializer.Serialize(profile, Json);

        static object Block(SOEvenBlock b) => new { rank = b.Rank,
            form = b.WittSign == 1 ? "split" : "nonsplit", unipotentLabel = b.UnipotentLabel };
    }
}

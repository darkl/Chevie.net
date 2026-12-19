namespace Chevie;

/// <summary>A formal character evaluated at one signed torus coordinate in Sp.</summary>
/// <param name="Character">The supplied name for this cycle's character.</param>
/// <param name="TorusDegree">Length L of the torus cycle.</param>
/// <param name="TorusSign">Return sign ε of the cycle, with character modulus q^L − ε.</param>
/// <param name="Orbit">Formal eigenvalue name xᵢ for a trace orbit, or null at a self-dual root.</param>
/// <param name="FieldDegree">Degree of the field containing xᵢ, or one for a constant.</param>
/// <param name="FrobeniusPower">Number of q-Frobenius steps applied to xᵢ, zero at a constant.</param>
/// <param name="Inverted">Whether to take the reciprocal after Frobenius. Each trace orbit
/// admits both choices at every power. Constants always have false here.</param>
/// <param name="Root">The constant +1 or −1 for a self-dual factor, or null for a trace orbit.</param>
public readonly record struct SpTorusCharacterAtom(
    string Character, int TorusDegree, int TorusSign, string? Orbit, long FieldDegree,
    int FrobeniusPower, bool Inverted, int? Root);

/// <summary>A product of formal character evaluations multiplied by a Green coefficient.</summary>
public sealed class SpDeligneLusztigTerm
{
    /// <summary>The product of the centralizer Green factors in q, including the degree sign for a regular character.</summary>
    public LaurentPolynomial Coefficient { get; }

    /// <summary>One atom per signed torus cycle, including evaluations at the constants ±1.</summary>
    public IReadOnlyList<SpTorusCharacterAtom> Atoms { get; }

    internal SpDeligneLusztigTerm(LaurentPolynomial coefficient, SpTorusCharacterAtom[] atoms)
        : this(coefficient, Array.AsReadOnly(atoms.ToArray())) { }

    private SpDeligneLusztigTerm(LaurentPolynomial coefficient, IReadOnlyList<SpTorusCharacterAtom> atoms)
    {
        Coefficient = coefficient;
        Atoms = atoms;
    }

    internal SpDeligneLusztigTerm Negated() => new(-Coefficient, Atoms);
}

/// <summary>The symbolic Deligne–Lusztig value R_T^Sp(θ) on a supplied odd-characteristic Jordan profile.</summary>
/// <remarks>
/// A cycle of length L can cover a trace orbit of degree d and sign s when d divides L
/// and its return sign is s^(L/d). It uses L/d units of multiplicity. Either sign is
/// allowed on a self-dual space, where the rational column determines the Green value.
/// The orbit conditions and availability of the supplied <see cref="SpJordanClass"/> apply.
/// </remarks>
public sealed class SpDeligneLusztigExpression
{
    /// <summary>The supplied symplectic class profile.</summary>
    public SpJordanClass Class { get; }

    /// <summary>Defining-weight indices along Frobenius, starting each cycle at its least index.</summary>
    public IReadOnlyList<IReadOnlyList<int>> TorusCycles { get; }

    /// <summary>Lengths of the cycles in increasing order of their least indices.</summary>
    public IReadOnlyList<int> TorusDegrees { get; }

    /// <summary>Return signs ε in cycle order. For a cycle covering k copies of
    /// a trace orbit, ε is the k-th power of <see cref="SpPrimary.Sign"/>.</summary>
    public IReadOnlyList<int> TorusSigns { get; }

    /// <summary>Formal character names in cycle order. The name at index i labels
    /// atom i in every <see cref="SpDeligneLusztigTerm.Atoms"/> list.</summary>
    public IReadOnlyList<string> Characters { get; }

    /// <summary>Character parameter moduli q^L − ε in cycle order.</summary>
    public IReadOnlyList<LaurentPolynomial> CharacterModuli { get; }

    /// <summary>
    /// For each cycle, terms follow profile order, then Frobenius power, then
    /// direct and reciprocal choices. An empty list gives the zero expression.
    /// </summary>
    public IReadOnlyList<SpDeligneLusztigTerm> Terms { get; }

    /// <summary>The sum of coefficients obtained by taking every torus character to be trivial.</summary>
    public LaurentPolynomial TrivialCharacterValue { get; }

    /// <summary>Matches signed torus cycles to the rational centralizer factors of a class in Sp(2n, q).</summary>
    /// <param name="label">The formal Jordan profile, with independent rational labels at +1 and −1.</param>
    /// <param name="word">A type C Weyl word. Generator 0 inverts weight 0. Generator i &gt; 0 swaps weights i − 1 and i.</param>
    /// <param name="characters">One distinct character identifier per cycle, starting with an ASCII letter and continuing with ASCII letters, digits or underscores.</param>
    /// <param name="maximumTerms">Positive limit on the number of distinct matching points, including reciprocal choices.</param>
    /// <exception cref="ArgumentNullException">The class, word, character list or a character name is null.</exception>
    /// <exception cref="ArgumentException">A name is invalid or repeated, or the number of names differs from the cycle count.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A generator is outside 0 through n − 1 or the limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">The expression exceeds the term limit.</exception>
    public SpDeligneLusztigExpression(SpJordanClass label, IReadOnlyList<int> word,
        IReadOnlyList<string> characters, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(word);
        ArgumentNullException.ThrowIfNull(characters);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Class = label;
        var chart = TorusChart.Symplectic(label.Dimension / 2, word, characters);
        TorusCycles = chart.Cycles;
        TorusSigns = chart.Signs;
        TorusDegrees = chart.Degrees;
        Characters = chart.Characters;
        CharacterModuli = chart.CharacterModuli();
        Terms = SpTorusPoints.Match(label, chart, maximumTerms);
        TrivialCharacterValue = Terms.Aggregate(LaurentPolynomial.Zero, (sum, term) => sum + term.Coefficient);
    }
}

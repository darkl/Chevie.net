namespace Chevie;

/// <summary>A formal character on one torus cycle evaluated at a signed Frobenius conjugate.</summary>
/// <param name="Character">The supplied character name for this cycle.</param>
/// <param name="TorusDegree">The cycle length, a multiple of the orbit degree.</param>
/// <param name="Orbit">The name of the primary eigenvalue representative.</param>
/// <param name="OrbitDegree">The exact period under x ↦ x^(−q).</param>
/// <param name="FrobeniusPower">The ordinary q-Frobenius power k, from zero through the period minus one.</param>
public readonly record struct GUTorusCharacterAtom(
    string Character, int TorusDegree, string Orbit, int OrbitDegree, int FrobeniusPower)
{
    /// <summary>Whether to invert the conjugate x^(q^k), giving x^((−q)^k).</summary>
    public bool Inverted => FrobeniusPower % 2 != 0;
}

/// <summary>One signed Green coefficient times the product of the ordered character atoms.</summary>
public sealed class GUDeligneLusztigTerm
{
    /// <summary>The exact coefficient in q.</summary>
    public LaurentPolynomial Coefficient { get; }

    /// <summary>One character evaluation per torus cycle, in cycle order.</summary>
    public IReadOnlyList<GUTorusCharacterAtom> Atoms { get; }

    internal GUDeligneLusztigTerm(LaurentPolynomial coefficient, ReadOnlySpan<TypeATorusPoint> atoms)
    {
        Coefficient = coefficient;
        var copy = new GUTorusCharacterAtom[atoms.Length];
        for (var i = 0; i < atoms.Length; i++)
        {
            var a = atoms[i];
            copy[i] = new(a.Character, a.TorusDegree, a.Orbit, a.OrbitDegree, a.FrobeniusPower);
        }
        Atoms = Array.AsReadOnly(copy);
    }
}

/// <summary>The symbolic Deligne–Lusztig value R_T^GU(n)(theta) on a supplied rational Jordan class.</summary>
/// <remarks>
/// Each torus cycle of length L selects an orbit of period d dividing L and consumes
/// L/d copies of that orbit. Its local Green factor uses GU for odd d and GL for even d.
/// The assumptions on the formal eigenvalues are those of <see cref="GUJordanClass"/>.
/// </remarks>
public sealed class GUDeligneLusztigExpression
{
    private readonly TypeATorusExpression<GUDeligneLusztigTerm> data;

    /// <summary>The supplied class, including the ordered primary components and orbit conditions.</summary>
    public GUJordanClass Class { get; }

    /// <summary>Zero-based natural-weight indices along signed Frobenius, ordered by the first (least) index of each cycle.</summary>
    public IReadOnlyList<IReadOnlyList<int>> TorusCycles => data.TorusCycles;

    /// <summary>Cycle lengths in the order of the formal character arguments.</summary>
    public IReadOnlyList<int> TorusDegrees => data.TorusDegrees;

    /// <summary>Character names in torus cycle order.</summary>
    public IReadOnlyList<string> Characters => data.Characters;

    /// <summary>Cyclic character parameter moduli q^L − (−1)^L in torus cycle order.</summary>
    public IReadOnlyList<LaurentPolynomial> CharacterModuli { get; }

    /// <summary>For each cycle in turn, terms follow primary order then signed Frobenius power. An empty sum is zero.</summary>
    public IReadOnlyList<GUDeligneLusztigTerm> Terms => data.Terms;

    /// <summary>The polynomial R_T^GU(n)(1), obtained by replacing all character atoms with one.</summary>
    public LaurentPolynomial TrivialCharacterValue => data.TrivialCharacterValue;

    /// <summary>Builds the formal sum using the natural weights of the unitary isometry group GU(n, q).</summary>
    /// <param name="label">A rational Jordan class in dimension n.</param>
    /// <param name="word">A Weyl word in zero-based adjacent transpositions. The empty word reverses the weights.</param>
    /// <param name="characters">One distinct identifier per torus cycle, in increasing order of the least index.</param>
    /// <param name="maximumTerms">Positive limit on the number of matching torus points, including all Frobenius powers.</param>
    /// <remarks>
    /// Identifiers start with an ASCII letter and continue with ASCII letters, digits or underscores.
    /// The atom at index i belongs to cycle i. Setting every atom to one gives <see cref="TrivialCharacterValue"/> without assigning a field size.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class, word, character list or a character name is null.</exception>
    /// <exception cref="ArgumentException">A name is invalid or repeated, or the number of names differs from the cycle count.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A generator is outside 0 through n − 2 or the term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">The expression exceeds the term limit.</exception>
    public GUDeligneLusztigExpression(GUJordanClass label, IReadOnlyList<int> word,
        IReadOnlyList<string> characters, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        Class = label;
        data = new(label.Dimension, label.Data, word, characters, maximumTerms,
            static (coefficient, atoms) => new GUDeligneLusztigTerm(coefficient, atoms));
        CharacterModuli = Array.AsReadOnly(TorusDegrees.Select(label.Data.FixedPoints).ToArray());
    }
}

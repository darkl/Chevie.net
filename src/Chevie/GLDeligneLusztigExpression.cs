namespace Chevie;

/// <summary>A formal character on one torus cycle evaluated at a Frobenius conjugate.</summary>
/// <param name="Character">The supplied character name for this cycle.</param>
/// <param name="TorusDegree">The cycle length, a multiple of the orbit degree.</param>
/// <param name="Orbit">The name of the primary eigenvalue representative.</param>
/// <param name="OrbitDegree">The exact period of the representative.</param>
/// <param name="FrobeniusPower">The exponent k in F^k applied to the representative, starting at zero.</param>
public readonly record struct GLTorusCharacterAtom(
    string Character, int TorusDegree, string Orbit, int OrbitDegree, int FrobeniusPower);

/// <summary>One signed Green coefficient times the product of the ordered character atoms.</summary>
public sealed class GLDeligneLusztigTerm
{
    /// <summary>The exact coefficient in q.</summary>
    public LaurentPolynomial Coefficient { get; }

    /// <summary>One character evaluation per torus cycle, in cycle order.</summary>
    public IReadOnlyList<GLTorusCharacterAtom> Atoms { get; }

    internal GLDeligneLusztigTerm(LaurentPolynomial coefficient, ReadOnlySpan<TypeATorusPoint> atoms)
    {
        Coefficient = coefficient;
        var copy = new GLTorusCharacterAtom[atoms.Length];
        for (var i = 0; i < atoms.Length; i++)
        {
            var a = atoms[i];
            copy[i] = new(a.Character, a.TorusDegree, a.Orbit, a.OrbitDegree, a.FrobeniusPower);
        }
        Atoms = Array.AsReadOnly(copy);
    }
}

/// <summary>The symbolic Deligne–Lusztig value R_T^GL(n)(theta) on a supplied rational Jordan class.</summary>
/// <remarks>
/// Character names label the coordinates of theta. Each term retains the orbit representative
/// and Frobenius power at each coordinate, even for equal characters on equal-length cycles.
/// The assumptions on the formal eigenvalues are those of <see cref="GLJordanClass"/>.
/// </remarks>
public sealed class GLDeligneLusztigExpression
{
    private readonly TypeATorusExpression<GLDeligneLusztigTerm> data;

    /// <summary>The supplied class, including the ordered primary components and orbit conditions.</summary>
    public GLJordanClass Class { get; }

    /// <summary>Zero-based natural-weight indices along F, ordered by the first (least) index of each cycle.</summary>
    public IReadOnlyList<IReadOnlyList<int>> TorusCycles => data.Chart.Cycles;

    /// <summary>Cycle lengths in the order of the formal character arguments.</summary>
    public IReadOnlyList<int> TorusDegrees => data.Chart.Degrees;

    /// <summary>Character names in torus cycle order.</summary>
    public IReadOnlyList<string> Characters => data.Chart.Characters;

    /// <summary>Nonzero terms in primary assignment order, then Frobenius power order. An empty sum is zero.</summary>
    public IReadOnlyList<GLDeligneLusztigTerm> Terms => data.Terms;

    /// <summary>The polynomial R_T^GL(n)(1), obtained by replacing all character atoms with one.</summary>
    public LaurentPolynomial TrivialCharacterValue => data.TrivialCharacterValue;

    /// <summary>Builds the formal sum using the standard natural weights of split GL(n).</summary>
    /// <param name="label">A rational Jordan class in dimension n.</param>
    /// <param name="word">A Weyl word in zero-based adjacent transpositions. The empty word gives a split torus.</param>
    /// <param name="characters">One nonblank name per torus cycle, in increasing order of the least index.</param>
    /// <param name="maximumTerms">Positive limit on the number of nonzero terms, including all Frobenius powers.</param>
    /// <remarks>
    /// Names can repeat. The atom at index i always belongs to cycle i. Setting every atom to
    /// one gives <see cref="TrivialCharacterValue"/> without assigning a field size.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class, word, character list or a character name is null.</exception>
    /// <exception cref="ArgumentException">A character name is blank or the number of names differs from the cycle count.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A generator is outside 0 through n − 2 or the term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">The expression exceeds the term limit.</exception>
    public GLDeligneLusztigExpression(GLJordanClass label, IReadOnlyList<int> word,
        IReadOnlyList<string> characters, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        Class = label;
        data = new(label.Dimension, label.Data, word, characters, maximumTerms,
            static (coefficient, atoms) => new GLDeligneLusztigTerm(coefficient, atoms));
    }
}

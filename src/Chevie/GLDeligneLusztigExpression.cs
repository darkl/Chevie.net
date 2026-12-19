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

    internal GLDeligneLusztigTerm(LaurentPolynomial coefficient, GLTorusCharacterAtom[] atoms)
    {
        Coefficient = coefficient;
        Atoms = Array.AsReadOnly(atoms.ToArray());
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
    /// <summary>The supplied class, including the ordered primary components and orbit conditions.</summary>
    public GLJordanClass Class { get; }

    /// <summary>Zero-based natural-weight indices along F, ordered by the first (least) index of each cycle.</summary>
    public IReadOnlyList<IReadOnlyList<int>> TorusCycles { get; }

    /// <summary>Cycle lengths in the order of the formal character arguments.</summary>
    public IReadOnlyList<int> TorusDegrees { get; }

    /// <summary>Character names in torus cycle order.</summary>
    public IReadOnlyList<string> Characters { get; }

    /// <summary>Nonzero terms in primary assignment order, then Frobenius power order. An empty sum is zero.</summary>
    public IReadOnlyList<GLDeligneLusztigTerm> Terms { get; }

    /// <summary>The polynomial R_T^GL(n)(1), obtained by replacing all character atoms with one.</summary>
    public LaurentPolynomial TrivialCharacterValue { get; }

    /// <summary>Builds the formal sum using the standard natural weights of split GL(n).</summary>
    /// <param name="label">A rational Jordan class in dimension n.</param>
    /// <param name="word">A Weyl word in zero-based adjacent transpositions. The empty word gives a split torus.</param>
    /// <param name="characters">One nonblank name per torus cycle, in increasing order of the least index.</param>
    /// <param name="maximumTerms">Positive limit on the number of nonzero terms, including all Frobenius powers.</param>
    /// <exception cref="ArgumentException">A character name is blank or the number of names differs from the cycle count.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A generator is outside 0 through n − 2 or the term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">The expression exceeds the term limit.</exception>
    public GLDeligneLusztigExpression(GLJordanClass label, IReadOnlyList<int> word,
        IReadOnlyList<string> characters, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(word);
        ArgumentNullException.ThrowIfNull(characters);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Class = label;
        TorusCycles = Cycles(label.Dimension, word);
        TorusDegrees = Array.AsReadOnly(TorusCycles.Select(c => c.Count).ToArray());
        if (characters.Count != TorusCycles.Count)
            throw new ArgumentException("Supply one character name per torus cycle.", nameof(characters));
        Characters = Array.AsReadOnly(characters.ToArray());
        foreach (var name in Characters) ArgumentException.ThrowIfNullOrWhiteSpace(name, nameof(characters));

        var terms = new List<GLDeligneLusztigTerm>();
        VisitPoints(label, TorusDegrees, Characters, new GLPrimaryGreen(), interleavePhases: false,
            (coefficient, atoms) =>
            {
                if (terms.Count >= maximumTerms)
                    throw new InvalidOperationException("The symbolic torus sum exceeds maximumTerms.");
                terms.Add(new GLDeligneLusztigTerm(coefficient, atoms));
            });
        Terms = terms.AsReadOnly();
        TrivialCharacterValue = Terms.Aggregate(LaurentPolynomial.Zero, (sum, term) => sum + term.Coefficient);
    }

    // In the standard GL frame, swapping positions in written order gives the permutation
    // from a weight to its Frobenius successor (TsChevie GeneralLinearExpression.ts).
    private static IReadOnlyList<IReadOnlyList<int>> Cycles(int n, IReadOnlyList<int> word)
    {
        var next = Enumerable.Range(0, n).ToArray();
        foreach (var i in word)
        {
            if (i < 0 || i >= n - 1)
                throw new ArgumentOutOfRangeException(nameof(word), i, "Invalid adjacent transposition.");
            (next[i], next[i + 1]) = (next[i + 1], next[i]);
        }

        var result = new List<IReadOnlyList<int>>();
        var seen = new bool[n];
        for (var first = 0; first < n; first++)
        {
            if (seen[first]) continue;
            var cycle = new List<int>();
            for (var j = first; !seen[j]; j = next[j])
            {
                seen[j] = true;
                cycle.Add(j);
            }
            result.Add(cycle.AsReadOnly());
        }
        return result.AsReadOnly();
    }

    // GeneralLinearTerms.ts expands phases after assigning every cycle. The ordinary
    // character expansion follows SignedBlockMatching.ts and interleaves these choices.
    // The visitor consumes the current point synchronously. Its atom buffer is reused.
    internal static void VisitPoints(GLJordanClass label, IReadOnlyList<int> degrees,
        IReadOnlyList<string> characters, GLPrimaryGreen green, bool interleavePhases,
        Action<LaurentPolynomial, GLTorusCharacterAtom[]> visit)
    {
        var primary = label.Primary;
        var remaining = primary.Select(p => p.Multiplicity).ToArray();
        var relative = primary.Select(_ => new List<int>()).ToArray();
        var atoms = new GLTorusCharacterAtom[degrees.Count];

        void Phases(int i, LaurentPolynomial coefficient)
        {
            if (i == atoms.Length)
            {
                visit(coefficient, atoms);
                return;
            }
            var atom = atoms[i];
            for (var power = 0; power < atom.OrbitDegree; power++)
            {
                atoms[i] = atom with { FrobeniusPower = power };
                Phases(i + 1, coefficient);
            }
        }

        void Assign(int i)
        {
            if (i == atoms.Length)
            {
                // Dimension equality forces every capacity to be exhausted.
                var coefficient = LaurentPolynomial.One;
                for (var j = 0; j < primary.Count; j++)
                {
                    var cycles = relative[j].OrderDescending().ToArray();
                    coefficient *= green.Column(primary[j])[cycles];
                }
                if (interleavePhases) visit(coefficient, atoms);
                else if (!coefficient.IsZero) Phases(0, coefficient);
                return;
            }

            for (var j = 0; j < primary.Count; j++)
            {
                var p = primary[j];
                if (degrees[i] % p.Degree != 0) continue;
                var length = degrees[i] / p.Degree;
                if (length > remaining[j]) continue;

                remaining[j] -= length;
                relative[j].Add(length);
                var phases = interleavePhases ? p.Degree : 1;
                for (var power = 0; power < phases; power++)
                {
                    atoms[i] = new(characters[i], degrees[i], p.Orbit, p.Degree, power);
                    Assign(i + 1);
                }
                relative[j].RemoveAt(relative[j].Count - 1);
                remaining[j] += length;
            }
        }

        Assign(0);
    }
}

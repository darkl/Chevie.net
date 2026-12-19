namespace Chevie;

// Preserve the character assignment when appending or removing a factor's cycles.
internal readonly record struct GLTorusCycle(int Degree, string Character);

// One Green cache per expression, shared across the torus choices of an ordinary row.
// The two traversal orders follow TsChevie (MIT, see PROVENANCE.md).
internal sealed class GLTorusPoints(GLJordanClass label)
{
    private readonly TypeAPrimaryGreen green = new(unitary: false);

    // GeneralLinearTerms.ts expands phases after assigning every cycle. The ordinary
    // character expansion follows SignedBlockMatching.ts and interleaves these choices.
    // The visitor consumes the current point synchronously. Its atom buffer is reused.
    internal void Visit(IReadOnlyList<GLTorusCycle> cycles, bool interleavePhases,
        Action<LaurentPolynomial, ReadOnlySpan<GLTorusCharacterAtom>> visit)
    {
        var primary = label.Primary;
        var remaining = primary.Select(p => p.Multiplicity).ToArray();
        var relative = primary.Select(_ => new List<int>()).ToArray();
        var atoms = new GLTorusCharacterAtom[cycles.Count];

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
                    var partition = relative[j].OrderDescending().ToArray();
                    coefficient *= green.Column(primary[j].Data)[partition];
                }
                if (interleavePhases) visit(coefficient, atoms);
                else if (!coefficient.IsZero) Phases(0, coefficient);
                return;
            }

            var cycle = cycles[i];
            for (var j = 0; j < primary.Count; j++)
            {
                var p = primary[j];
                if (cycle.Degree % p.Degree != 0) continue;
                var length = cycle.Degree / p.Degree;
                if (length > remaining[j]) continue;

                remaining[j] -= length;
                relative[j].Add(length);
                var phases = interleavePhases ? p.Degree : 1;
                for (var power = 0; power < phases; power++)
                {
                    atoms[i] = new(cycle.Character, cycle.Degree, p.Orbit, p.Degree, power);
                    Assign(i + 1);
                }
                relative[j].RemoveAt(relative[j].Count - 1);
                remaining[j] += length;
            }
        }

        Assign(0);
    }
}

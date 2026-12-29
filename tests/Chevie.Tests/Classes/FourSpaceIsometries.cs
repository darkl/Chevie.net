namespace Chevie.Tests;

// Independent four-space model over F3 with Gram matrix diag(1,1,1,witt).
// Encode a vector by its four base-three digits. An isometry acts on the
// 81 vectors and its images of the four basis vectors determine it.
internal static class FourSpaceIsometries
{
    private readonly record struct Frame(int A, int B, int C, int D);

    internal static List<(int Sign, int Size)> ClassSizes(int witt)
    {
        var vectors = Enumerable.Range(0, 81).ToArray();
        var reflections = Reflections(vectors, witt).ToArray();
        var group = new Dictionary<Frame, (int Sign, int[] Action)>();
        var queue = new Queue<Frame>();
        var identity = new Frame(1, 3, 9, 27);
        group.Add(identity, (1, vectors));
        queue.Enqueue(identity);
        while (queue.TryDequeue(out var frame))
        {
            var (sign, action) = group[frame];
            foreach (var r in reflections)
            {
                var next = new Frame(r[frame.A], r[frame.B], r[frame.C], r[frame.D]);
                if (group.ContainsKey(next)) continue;
                group.Add(next, (-sign, action.Select(x => r[x]).ToArray()));
                queue.Enqueue(next);
            }
        }

        // Conjugation by the same generating reflections partitions the group.
        var seen = new HashSet<Frame>();
        var result = new List<(int, int)>();
        foreach (var start in group.Keys)
        {
            if (!seen.Add(start)) continue;
            queue.Enqueue(start);
            var size = 0;
            while (queue.TryDequeue(out var frame))
            {
                size++;
                var g = group[frame].Action;
                foreach (var r in reflections)
                {
                    int Image(int v) => r[g[r[v]]];
                    var conjugate = new Frame(Image(1), Image(3), Image(9), Image(27));
                    if (seen.Add(conjugate)) queue.Enqueue(conjugate);
                }
            }
            result.Add((group[start].Sign, size));
        }
        return result;
    }

    private static IEnumerable<int[]> Reflections(int[] vectors, int witt)
    {
        foreach (var u in vectors)
        {
            var norm = Dot(u, u);
            if (norm == 0 || u > Add(0, 2, u)) continue;
            // In F3, −2 = 1 and each nonzero norm equals its inverse.
            yield return vectors.Select(v => Add(v, norm * Dot(v, u), u)).ToArray();
        }

        int Dot(int v, int u) => (v % 3 * (u % 3) + v / 3 % 3 * (u / 3 % 3) +
            v / 9 % 3 * (u / 9 % 3) + witt * (v / 27) * (u / 27) + 6) % 3;

        static int Add(int v, int k, int u)
        {
            var sum = 0;
            for (var place = 1; place <= 27; place *= 3)
                sum += (v / place + k * (u / place)) % 3 * place;
            return sum;
        }
    }
}

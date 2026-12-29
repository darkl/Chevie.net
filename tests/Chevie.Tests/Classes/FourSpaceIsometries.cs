namespace Chevie.Tests;

// Independent four-space model over F3 with Gram matrix diag(1,1,1,witt).
// Encode a vector by its four base-three digits. An isometry acts on the
// 81 vectors and its images of the four basis vectors determine it.
internal static class FourSpaceIsometries
{
    private readonly record struct Frame(int A, int B, int C, int D);

    internal static List<(int Sign, int Size)> ClassSizes(int witt) =>
        Classes(witt).Select(c => (c.Sign, c.Members.Count)).ToList();

    // Negatives act on e_i as the original isometry does on 2e_i.
    // Join the conjugacy classes of g and −g, then count scalar pairs.
    internal static IEnumerable<(int Sign, int Stabilizer, int Size)> ProjectiveClasses(int witt)
    {
        var classes = Classes(witt);
        var owners = new Dictionary<Frame, int>();
        for (var i = 0; i < classes.Count; i++)
            foreach (var g in classes[i].Members) owners.Add(new(g[1], g[3], g[9], g[27]), i);
        for (var i = 0; i < classes.Count; i++)
        {
            var (sign, members) = classes[i];
            var g = members[0];
            var opposite = owners[new(g[2], g[6], g[18], g[54])];
            if (opposite < i) continue;
            var fixedClass = opposite == i;
            yield return (sign, fixedClass ? 2 : 1, fixedClass ? members.Count / 2 : members.Count);
        }
    }

    // Entry [k,i,j] counts the x in class k with g_i x in class j.
    // Each slice k acts by the corresponding class sum on class functions.
    internal static (int[] Signs, int[] Sizes, int[] Inverse, int[,,] Products) ClassAlgebra(int witt)
    {
        var classes = Classes(witt);
        var index = new Dictionary<Frame, int>();
        var n = classes.Count;
        for (var i = 0; i < n; i++)
            foreach (var g in classes[i].Members) index.Add(new(g[1], g[3], g[9], g[27]), i);

        var inverse = new int[n];
        var products = new int[n, n, n];
        for (var i = 0; i < n; i++)
        {
            var g = classes[i].Members[0];
            int Preimage(int v) => Array.IndexOf(g, v);
            inverse[i] = index[new(Preimage(1), Preimage(3), Preimage(9), Preimage(27))];
            for (var k = 0; k < n; k++)
            foreach (var x in classes[k].Members)
            {
                var product = new Frame(g[x[1]], g[x[3]], g[x[9]], g[x[27]]);
                products[k, i, index[product]]++;
            }
        }
        return (classes.Select(c => c.Sign).ToArray(), classes.Select(c => c.Members.Count).ToArray(), inverse, products);
    }

    private static List<(int Sign, List<int[]> Members)> Classes(int witt)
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
        var result = new List<(int, List<int[]>)>();
        foreach (var start in group.Keys)
        {
            if (!seen.Add(start)) continue;
            queue.Enqueue(start);
            var members = new List<int[]>();
            while (queue.TryDequeue(out var frame))
            {
                var g = group[frame].Action;
                members.Add(g);
                foreach (var r in reflections)
                {
                    int Image(int v) => r[g[r[v]]];
                    var conjugate = new Frame(Image(1), Image(3), Image(9), Image(27));
                    if (seen.Add(conjugate)) queue.Enqueue(conjugate);
                }
            }
            result.Add((group[start].Sign, members));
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

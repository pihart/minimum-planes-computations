// Exhaustive signed-triangle basis search for D5. See PROOF.md.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

using Integer = int64_t;
using Row = int[10];
using Matrix = Integer[40][40];
Row rows[40];
int path[10], best = 0;
Integer nodes = 0, leaves = 0;

void require(bool condition, const char* message) {
    if (!condition) { fprintf(stderr, "%s\n", message); exit(1); }
}
Integer divide_exactly(Integer numerator, Integer denominator) {
    require(denominator != 0 && numerator % denominator == 0,
            "Nonexact fraction-free division");
    return numerator / denominator;
}

// Independent of the projected-Gram recurrence: eliminate the actual ten rows.
Integer determinant() {
    Integer a[10][10], previous = 1;
    for (int i = 0; i < 10; ++i)
        for (int j = 0; j < 10; ++j) a[i][j] = rows[path[i]][j];
    for (int i = 0; i < 9; ++i) {
        int pivot = i;
        while (pivot < 10 && a[pivot][i] == 0) ++pivot;
        if (pivot == 10) return 0;
        if (pivot != i)
            for (int j = i; j < 10; ++j) {
                Integer temp = a[pivot][j]; a[pivot][j] = a[i][j]; a[i][j] = temp;
            }
        for (int k = i + 1; k < 10; ++k)
            for (int j = i + 1; j < 10; ++j)
                a[k][j] = divide_exactly(a[k][j] * a[i][i] - a[k][i] * a[i][j], previous);
        previous = a[i][i];
    }
    return a[9][9] < 0 ? -a[9][9] : a[9][9];
}

// g_ab is p times the residual inner product after projecting off the prefix.
// Only upper-triangular entries for still available rows are read.
void visit(int depth, int start, Integer p, const Matrix& g) {
    ++nodes;
    require(p > 0 && p <= 59049, "Invalid prefix Gram determinant"); // 3^10
    if (depth == 10) {
        ++leaves;
        Integer value = determinant();
        require(value % 16 == 0 && value * value == p,
                "Leaf determinant, covolume or Gram mismatch");
        if (value > best) {
            best = static_cast<int>(value);
            printf("det %d rows", best);
            for (int x : path) printf(" %d", x);
            printf("\n");
        }
        return;
    }
    Integer bound = p;
    for (int j = depth; j < 10; ++j) bound *= 3;
    // Every nonzero ambient determinant is a multiple of exterior covolume 16.
    if (bound < (best + 16LL) * (best + 16LL)) return;
    for (int i = start; i <= 40 - (10 - depth); ++i) {
        if (depth == 0 && i != 0) break; // signed-permutation transitivity
        Integer q = g[i][i];
        require(q >= 0, "Negative residual norm");
        if (q == 0) continue;
        path[depth] = i;
        Matrix h; // never read at a leaf
        if (depth < 9)
            for (int a = i + 1; a < 40; ++a)
                for (int b = a; b < 40; ++b)
                    h[a][b] = divide_exactly(q * g[a][b] - g[i][a] * g[i][b], p);
        visit(depth + 1, i + 1, q, h);
    }
}

int main() {
    int edge[5][5], edge_count = 0, count = 0;
    for (int i = 0; i < 5; ++i)
        for (int j = i + 1; j < 5; ++j) edge[i][j] = edge_count++;
    for (int i = 0; i < 5; ++i)
        for (int j = i + 1; j < 5; ++j)
            for (int k = j + 1; k < 5; ++k)
                for (int s = -1; s <= 1; s += 2)
                    for (int t = -1; t <= 1; t += 2) {
                        Row row{};
                        row[edge[i][j]] = 1; row[edge[i][k]] = s; row[edge[j][k]] = t;
                        for (int z = 0; z < 10; ++z) rows[count][z] = row[z];
                        ++count;
                    }
    require(count == 40 && edge_count == 10, "Incorrect signed-triangle shell");
    Matrix gram{};
    for (int a = 0; a < 40; ++a)
        for (int b = a; b < 40; ++b)
            for (int i = 0; i < 10; ++i) gram[a][b] += rows[a][i] * rows[b][i];
    visit(0, 0, 1, gram);
    printf("maximum %d index %d nodes %lld leaves %lld\n", best, best / 16,
                static_cast<long long>(nodes), static_cast<long long>(leaves));
}

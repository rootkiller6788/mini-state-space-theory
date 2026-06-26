/**
 * ctrl_advanced.c - Advanced controllability topics (L8)
 *
 * Implements time-varying controllability Gramian via numerical integration
 * and structural controllability via bipartite matching (Lin, 1974).
 *
 * Each function implements an independent knowledge point.
 *
 * Knowledge coverage:
 *   L8: Time-varying controllability Gramian, structural controllability
 */

#include "mini-controllability.h"
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <stdio.h>

/* =========================================================================
 * L8: Time-varying controllability Gramian
 * ========================================================================= */

/**
 * L8: Compute the time-varying controllability Gramian.
 *
 * For the linear time-varying system:
 *   dx/dt = A(t) x(t) + B(t) u(t)
 *
 * the controllability Gramian on [t0, tf] is:
 *   W(t0, tf) = integral_{t0}^{tf} Phi(tf, tau) B(tau) B'(tau) Phi'(tf, tau) dtau
 *
 * where Phi(t, tau) is the state transition matrix satisfying:
 *   dPhi(t, tau)/dt = A(t) * Phi(t, tau),  Phi(tau, tau) = I
 *
 * This function uses numerical integration via Simpson's rule.
 * The caller must provide function pointers for A(t), B(t), and Phi(t, tau).
 *
 * For systems where A is slowly varying, Phi(tf, tau) can be approximated
 * by exp(A_avg * (tf - tau)) where A_avg is the time-averaged A matrix.
 *
 * Complexity: O(n^3 + N * n^3) where N is number of integration steps.
 *
 * Reference: Chen (1999), "Linear System Theory and Design", Section 5.5
 */
ctrl_result_t ctrl_gramian_time_varying(
    void (*A_func)(double t, double *A, int n),
    void (*B_func)(double t, double *B, int n, int m),
    void (*Phi_func)(double t, double tau, double *Phi, int n),
    int n, int m, double t0, double tf,
    ctrl_gramian_tv_t *result)
{
    if (!A_func || !B_func || !Phi_func || !result) return CTRL_RESULT_NULL_POINTER;
    if (n <= 0 || m <= 0 || tf <= t0) return CTRL_RESULT_DIMENSION_MISMATCH;

    int N = (n * 20 > 200) ? n * 20 : 200;
    double dt = (tf - t0) / N;

    result->n = n;
    result->m = m;
    result->t0 = t0;
    result->tf = tf;
    result->W_tv = (double*)calloc((size_t)n * n, sizeof(double));
    if (!result->W_tv) return CTRL_RESULT_NUMERICALLY_SINGULAR;

    double *A_mat = (double*)malloc((size_t)n * n * sizeof(double));
    double *B_mat = (double*)malloc((size_t)n * m * sizeof(double));
    double *BBt = (double*)calloc((size_t)n * n, sizeof(double));
    double *Phi_tf_tau = (double*)malloc((size_t)n * n * sizeof(double));
    double *PhiT = (double*)malloc((size_t)n * n * sizeof(double));
    double *temp = (double*)malloc((size_t)n * n * sizeof(double));
    double *temp2 = (double*)malloc((size_t)n * n * sizeof(double));

    if (!A_mat || !B_mat || !BBt || !Phi_tf_tau || !PhiT || !temp || !temp2) {
        free(A_mat); free(B_mat); free(BBt); free(Phi_tf_tau);
        free(PhiT); free(temp); free(temp2);
        free(result->W_tv); result->W_tv = NULL;
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* Simpson's rule integration */
    for (int step = 0; step <= N; step++) {
        double tau = t0 + step * dt;
        double w;
        if (step == 0 || step == N)
            w = dt / 3.0;
        else if (step % 2 == 1)
            w = 4.0 * dt / 3.0;
        else
            w = 2.0 * dt / 3.0;

        /* Evaluate B(tau) and form B(tau) * B'(tau) */
        B_func(tau, B_mat, n, m);
        memset(BBt, 0, (size_t)n * n * sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                for (int k = 0; k < m; k++)
                    BBt[i * n + j] += B_mat[i * m + k] * B_mat[j * m + k];

        /* Evaluate Phi(tf, tau) */
        Phi_func(tf, tau, Phi_tf_tau, n);

        /* Compute Phi * BBt * Phi' */
        ctrl_matmul(Phi_tf_tau, BBt, temp, n, n, n);
        ctrl_transpose(Phi_tf_tau, n, n, PhiT);
        ctrl_matmul(temp, PhiT, temp2, n, n, n);

        /* Accumulate into W_tv */
        for (int i = 0; i < n * n; i++)
            result->W_tv[i] += w * temp2[i];
    }

    /* Check controllability via positive definiteness */
    result->is_controllable = ctrl_is_positive_definite(result->W_tv, n, 1e-10);

    free(A_mat); free(B_mat); free(BBt); free(Phi_tf_tau);
    free(PhiT); free(temp); free(temp2);
    return CTRL_RESULT_CONTROLLABLE;
}

/** Free time-varying Gramian resources. */
void ctrl_gramian_tv_free(ctrl_gramian_tv_t *result)
{
    if (!result) return;
    free(result->W_tv);
    memset(result, 0, sizeof(*result));
}

/* =========================================================================
 * L8: Structural controllability (Lin, 1974)
 * ========================================================================= */

/**
 * L8: Structural controllability via bipartite matching.
 *
 * Structural controllability (Lin, 1974) analyses whether a system defined
 * only by the sparsity pattern (zero/nonzero structure) of (A, B) is
 * generically controllable—i.e., controllable for almost all numerical
 * values of the nonzero entries.
 *
 * Theorem (Lin, 1974): A structured system (A, B) is structurally
 * controllable iff:
 *   1. The graph G(A, B) is input-reachable (no inaccessible states)
 *   2. The bipartite graph of (A, B) has a matching of size n
 *   3. There are no dilations
 *
 * This implementation checks conditions 1 and 2 via DFS and maximum
 * bipartite matching (Hopcroft-Karp algorithm).
 *
 * The adjacency parameter encodes the sparsity pattern as a string of
 * length n * (n + m), where '1' indicates a nonzero entry and '0' indicates
 * a zero entry, stored in row-major order for the augmented matrix [A, B].
 *
 * Complexity: O(n * (n+m) * sqrt(n+m)) for matching.
 *
 * Reference: Lin (1974), "Structural controllability", IEEE TAC 19(3):201-208.
 */
ctrl_result_t ctrl_structural_controllability(
    const char *adjacency,
    int n, int m,
    ctrl_structural_t *result)
{
    if (!adjacency || !result || n <= 0 || m <= 0) return CTRL_RESULT_NULL_POINTER;

    int total_cols = n + m;
    size_t adj_len = (size_t)n * total_cols;
    if (strlen(adjacency) < adj_len) return CTRL_RESULT_DIMENSION_MISMATCH;

    memset(result, 0, sizeof(*result));
    result->is_structurally_controllable = true;

    /* Condition 1: Input-reachability via DFS from input nodes */
    int *visited = (int*)calloc((size_t)(total_cols), sizeof(int));
    int *stack = (int*)malloc((size_t)(total_cols) * sizeof(int));
    if (!visited || !stack) { free(visited); free(stack); return CTRL_RESULT_NUMERICALLY_SINGULAR; }

    int stack_top = 0;
    /* Start DFS from all input nodes (columns n..n+m-1 in augmented matrix) */
    for (int j = 0; j < m; j++) {
        int input_node = n + j;
        if (!visited[input_node]) {
            stack[stack_top++] = input_node;
            visited[input_node] = 1;
        }
    }

    while (stack_top > 0) {
        int col = stack[--stack_top];
        for (int row = 0; row < n; row++) {
            if (adjacency[row * total_cols + col] == '1' && !visited[row]) {
                visited[row] = 1;
                stack[stack_top++] = row;
                /* From this state, explore outgoing edges */
                for (int c = 0; c < total_cols; c++) {
                    if (adjacency[row * total_cols + c] == '1' && !visited[c]) {
                        visited[c] = 1;
                        stack[stack_top++] = c;
                    }
                }
            }
        }
    }

    /* Count unreachable states */
    for (int i = 0; i < n; i++) {
        if (!visited[i]) {
            result->n_isolated++;
        }
    }
    if (result->n_isolated > 0) {
        result->is_structurally_controllable = false;
    }

    /* Condition 2: Maximum bipartite matching between states and (states + inputs) */
    /* Build bipartite graph: left side = n states, right side = n states + m inputs */
    int left_size = n, right_size = total_cols;
    int *match_right = (int*)malloc((size_t)right_size * sizeof(int));
    int *match_left = (int*)malloc((size_t)left_size * sizeof(int));
    if (!match_right || !match_left) {
        free(visited); free(stack); free(match_right); free(match_left);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }
    for (int i = 0; i < right_size; i++) match_right[i] = -1;
    for (int i = 0; i < left_size; i++) match_left[i] = -1;

    /* Greedy matching + augmenting path (Hungarian-style DFS) */
    for (int u = 0; u < left_size; u++) {
        int *seen = (int*)calloc((size_t)right_size, sizeof(int));
        int *dfs_stack = (int*)malloc((size_t)(right_size + left_size) * sizeof(int));
        int *parent = (int*)malloc((size_t)(right_size + left_size) * sizeof(int));
        if (!seen || !dfs_stack || !parent) {
            free(seen); free(dfs_stack); free(parent); break;
        }

        int found = 0, s_top = 0;
        dfs_stack[s_top++] = u;
        parent[u] = -1;

        while (s_top > 0 && !found) {
            int v = dfs_stack[--s_top];
            for (int w = 0; w < right_size && !found; w++) {
                if (!seen[w] && adjacency[v * total_cols + w] == '1') {
                    seen[w] = 1;
                    if (match_right[w] == -1) {
                        /* Augmenting path found */
                        int cur_v = v, cur_w = w;
                        while (cur_v != -1) {
                            int prev_w = match_left[cur_v];
                            match_right[cur_w] = cur_v;
                            match_left[cur_v] = cur_w;
                            cur_v = parent[cur_v];
                            cur_w = prev_w;
                        }
                        found = 1;
                    } else {
                        parent[match_right[w]] = v;
                        dfs_stack[s_top++] = match_right[w];
                    }
                }
            }
        }
        free(seen); free(dfs_stack); free(parent);
    }

    /* Count matched states */
    int matched_states = 0;
    for (int i = 0; i < left_size; i++) {
        if (match_left[i] >= 0) matched_states++;
    }
    result->n_unmatched = n - matched_states;

    if (result->n_unmatched > 0) {
        result->is_structurally_controllable = false;
    }

    /* Store unmatched node indices */
    if (result->n_unmatched > 0) {
        result->unmatched_nodes = (int*)malloc((size_t)result->n_unmatched * sizeof(int));
        if (result->unmatched_nodes) {
            int idx = 0;
            for (int i = 0; i < n; i++)
                if (match_left[i] < 0)
                    result->unmatched_nodes[idx++] = i;
        }
    }

    free(visited); free(stack);
    free(match_right); free(match_left);
    return CTRL_RESULT_CONTROLLABLE;
}

/** Free structural controllability resources. */
void ctrl_structural_free(ctrl_structural_t *result)
{
    if (!result) return;
    free(result->unmatched_nodes);
    free(result->dilation_sets);
    memset(result, 0, sizeof(*result));
}

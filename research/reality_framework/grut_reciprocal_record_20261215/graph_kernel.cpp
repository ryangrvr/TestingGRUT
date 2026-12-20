#include <cmath>
#include <cstddef>

namespace {

// Sparse real incidence operator with sorted row entries.
void apply_incidence(int rows, const int* rows_from, const int* columns,
                     const double* values, const double* field, double* action) {
    for (int row = 0; row < rows; ++row) {
        double value = 0.0;
        for (int j = rows_from[row]; j < rows_from[row + 1]; ++j) {
            value += values[j] * field[columns[j]];
        }
        action[row] = value;
    }
}

}  // namespace

extern "C" void graph_rhs(
    int nv, int ne, int nf, int nc, double inverse_spacing,
    const int* cell_vertices, const int* cell_edges, const int* cell_faces,
    const int* origin, const int* target,
    const int* curl_ptr, const int* curl_index, const double* curl_sign,
    const int* curl_transpose_ptr, const int* curl_transpose_index,
    const double* curl_transpose_sign, const double* cell_weight,
    const double* edge_weight, const double* face_weight, const bool* bare_edge,
    const bool* bare_face, const double* state, double* rhs, double* workspace) {
    const double* potential = state;
    const double* electric_momentum = potential + ne;
    const double* r = electric_momentum + ne;
    const double* chi = r + nv;
    const double* pr = chi + nv;
    const double* pchi = pr + nv;
    double* rate_a = rhs;
    double* rate_electric = rate_a + ne;
    double* rate_r = rate_electric + ne;
    double* rate_chi = rate_r + nv;
    double* force_r = rate_chi + nv;
    double* force_chi = force_r + nv;
    double* u = workspace;
    double* reciprocal = u + nv;
    double* reciprocal_squared = reciprocal + nv;
    double* displacement = reciprocal_squared + nv;
    double* magnetic = displacement + ne;
    double* magnetic_load = magnetic + nf;

    apply_incidence(nf, curl_ptr, curl_index, curl_sign, potential, magnetic);
    for (int v = 0; v < nv; ++v) {
        u[v] = std::exp(r[v]);
        reciprocal[v] = 1.0 / u[v];
        reciprocal_squared[v] = reciprocal[v] * reciprocal[v];
        rate_r[v] = pr[v] / cell_weight[v];
        rate_chi[v] = pchi[v] * u[v] * u[v] / cell_weight[v];
        force_r[v] = -pchi[v] * rate_chi[v]
                     - 0.5 * cell_weight[v] * (u[v] - (1.0 + chi[v]*chi[v])/u[v]);
        force_chi[v] = -cell_weight[v] * chi[v] / u[v];
    }
    for (int e = 0; e < ne; ++e) {
        displacement[e] = electric_momentum[e] / edge_weight[e];
        rate_a[e] = bare_edge[e] ? -displacement[e] : 0.0;
    }
    for (int f = 0; f < nf; ++f) {
        magnetic_load[f] = bare_face[f] ? face_weight[f] * magnetic[f] : 0.0;
    }
    for (int corner = 0; corner < nc; ++corner) {
        int v = cell_vertices[corner];
        double response_r = 0.0;
        double response_chi = 0.0;
        for (int axis = 0; axis < 3; ++axis) {
            int e = cell_edges[axis * nc + corner];
            int f = cell_faces[axis * nc + corner];
            double induction = magnetic[f];
            double electric = (displacement[e] - chi[v] * induction) * reciprocal[v];
            double magnetic_intensity = u[v] * induction - chi[v] * electric;
            rate_a[e] -= electric / 8.0;
            magnetic_load[f] += magnetic_intensity / 8.0;
            response_r += 0.5 * u[v] * (electric*electric - induction*induction);
            response_chi += electric * induction;
        }
        force_r[v] += response_r / 8.0;
        force_chi[v] += response_chi / 8.0;
    }
    for (int e = 0; e < ne; ++e) {
        if (!bare_edge[e]) {
            rate_a[e] /= edge_weight[e];
        }
        int i = origin[e];
        int j = target[e];
        double dr = inverse_spacing * (r[j] - r[i]);
        double dc = inverse_spacing * (chi[j] - chi[i]);
        double radial = inverse_spacing * edge_weight[e] * dr;
        double mixing = 0.5 * inverse_spacing * edge_weight[e]
                        * (reciprocal_squared[i] + reciprocal_squared[j]) * dc;
        double link = 0.5 * edge_weight[e] * dc * dc;
        force_r[i] += radial + link * reciprocal_squared[i];
        force_r[j] += -radial + link * reciprocal_squared[j];
        force_chi[i] += mixing;
        force_chi[j] -= mixing;
    }
    apply_incidence(ne, curl_transpose_ptr, curl_transpose_index, curl_transpose_sign,
                    magnetic_load, rate_electric);
}





// ------------------



#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>
#include "json.hpp"  // nlohmann/json header

using json = nlohmann::json;
using namespace std;

// Decode y string in given base to integer
int decodeY(const string& y_encoded, int base) {
    int result = 0;
    for (char ch : y_encoded) {
        int digit = ch - '0';  // assumes digits only 0-9, extend if needed
        result = result * base + digit;
    }
    return result;
}

// Gaussian elimination to solve linear system A * coeffs = y
vector<double> gaussianElimination(vector<vector<double>> A, vector<double> y) {
    int n = A.size();

    for (int i = 0; i < n; i++) {
        // Partial pivoting
        int maxRow = i;
        for (int k = i + 1; k < n; k++) {
            if (abs(A[k][i]) > abs(A[maxRow][i])) {
                maxRow = k;
            }
        }
        swap(A[i], A[maxRow]);
        swap(y[i], y[maxRow]);

        // Eliminate below
        for (int k = i + 1; k < n; k++) {
            double factor = A[k][i] / A[i][i];
            for (int j = i; j < n; j++) {
                A[k][j] -= factor * A[i][j];
            }
            y[k] -= factor * y[i];
        }
    }

    // Back substitution
    vector<double> coeffs(n);
    for (int i = n - 1; i >= 0; i--) {
        double sum = y[i];
        for (int j = i + 1; j < n; j++) {
            sum -= A[i][j] * coeffs[j];
        }
        coeffs[i] = sum / A[i][i];
    }
    return coeffs;
}

int main() {
    ifstream file("input.json");
    if (!file.is_open()) {
        cerr << "Error opening input.json\n";
        return 1;
    }

    json j;
    file >> j;

    int n = j["keys"]["n"];
    int k = j["keys"]["k"];

    if (n < k) {
        cerr << "Not enough roots provided to solve the polynomial\n";
        return 1;
    }

    vector<double> x_vals;
    vector<double> y_vals;

    for (auto& el : j.items()) {
        if (el.key() == "keys") continue;

        int x = stoi(el.key());
        string base_str = el.value()["base"];
        string y_encoded = el.value()["value"];

        int base = stoi(base_str);
        int y_decoded = decodeY(y_encoded, base);

        x_vals.push_back(x);
        y_vals.push_back(y_decoded);
    }

    // Degree of polynomial
    int m = k - 1;

    // Prepare Vandermonde matrix for first k points (x^0 ... x^m)
    vector<vector<double>> A(k, vector<double>(k, 1));
    for (int i = 0; i < k; i++) {
        for (int j = 1; j < k; j++) {
            A[i][j] = A[i][j - 1] * x_vals[i];
        }
    }

    vector<double> y_subset(y_vals.begin(), y_vals.begin() + k);

    // Solve for polynomial coefficients
    vector<double> coeffs = gaussianElimination(A, y_subset);

    cout << fixed << setprecision(4);
    cout << "Polynomial coefficients (from a0 to a" << m << "):\n";
    for (int i = 0; i <= m; i++) {
        cout << "a" << i << " = " << coeffs[i] << "\n";
    }

    cout << "\nSecret (constant term c) = " << coeffs[0] << "\n";

    return 0;
}

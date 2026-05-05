#ifndef LBFGS_H
#define LBFGS_H

#include "eigenIncludes.h"
#include <vector>
#include <deque>

/// Lightweight L-BFGS for solving F(x) = 0 (nonlinear equations).
/// Approximates the inverse Jacobian H_k ≈ J^{-1} via the two-loop recursion.
///
///   s_k = x_{k+1} - x_k      (step in state)
///   y_k = F_{k+1} - F_k      (difference in residuals)
///   rho_k = 1 / (y_k^T s_k)
///
/// The direction is:  d = -H_k * F_k
class LBFGS
{
public:
    /// Default constructor — call setup() before use
    LBFGS() : n_(0), m_(0), gamma_(1.0), cur_(0), size_(0) {}

    LBFGS(int n, int m = 6)
        : n_(n), m_(m), gamma_(1.0), cur_(0), size_(0)
    {
        resize(n, m);
    }

    /// (Re)initialize with given dimension and memory
    void setup(int n, int m = 6)
    {
        n_ = n; m_ = m; gamma_ = 1.0; cur_ = 0; size_ = 0;
        resize(n, m);
    }

    /// Reset all history
    void reset()
    {
        gamma_ = 1.0;
        cur_   = 0;
        size_  = 0;
        for (int i = 0; i < m_; ++i) {
            S_[i].setZero();
            Y_[i].setZero();
            rho_[i] = 0.0;
        }
    }

    /// Compute direction d = -H_k * g using the two-loop recursion.
    /// Returns false if no history exists (degenerates to scaled gradient).
    bool computeDirection(const VectorXd& g, VectorXd& d)
    {
        d = g;
        if (size_ == 0) {
            d = -gamma_ * g;   // fallback: scaled negative gradient
            return false;
        }

        VectorXd alpha(m_);
        VectorXd q = g;

        // --- First loop (reverse order of history) ---
        for (int i = 0; i < size_; ++i) {
            int idx = (cur_ - 1 - i + m_) % m_;
            alpha(i) = rho_[idx] * S_[idx].dot(q);
            q -= alpha(i) * Y_[idx];
        }

        // --- Scaling ---
        VectorXd r = gamma_ * q;

        // --- Second loop (forward order) ---
        for (int i = size_ - 1; i >= 0; --i) {
            int idx = (cur_ - 1 - i + m_) % m_;
            double beta = rho_[idx] * Y_[idx].dot(r);
            r += (alpha(i) - beta) * S_[idx];
        }

        d = -r;   // direction = -H_k * F_k
        return true;
    }

    /// Update the L-BFGS history with a new (s, y) pair.
    /// s = x_new - x_old,  y = F_new - F_old.
    /// Returns false if the update is skipped (degenerate curvature).
    bool update(const VectorXd& s, const VectorXd& y)
    {
        double yTs = y.dot(s);
        if (yTs <= 1e-14 * s.squaredNorm()) {
            return false;   // skip: curvature too small or negative
        }

        S_[cur_]   = s;
        Y_[cur_]   = y;
        rho_[cur_] = 1.0 / yTs;

        // Update gamma (scaling factor) using the most recent pair
        gamma_ = yTs / y.squaredNorm();
        if (gamma_ <= 0.0 || !std::isfinite(gamma_)) {
            gamma_ = 1.0;
        }

        cur_ = (cur_ + 1) % m_;
        if (size_ < m_) size_++;
        return true;
    }

    int memory()  const { return m_; }
    int stored()  const { return size_; }

private:
    void resize(int n, int m)
    {
        S_.resize(m, VectorXd::Zero(n));
        Y_.resize(m, VectorXd::Zero(n));
        rho_.assign(m, 0.0);
    }

    int n_;                           // DOF count
    int m_;                           // history size
    double gamma_;                    // initial Hessian scaling
    int cur_;                         // circular buffer write position
    int size_;                        // current number of stored pairs
    std::vector<VectorXd> S_;         // s_k history (circular)
    std::vector<VectorXd> Y_;         // y_k history (circular)
    std::vector<double>   rho_;       // 1/(y_k^T s_k)
};

#endif // LBFGS_H

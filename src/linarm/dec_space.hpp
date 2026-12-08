#ifndef LINARM_DEC_SPACE_HPP
#define LINARM_DEC_SPACE_HPP
// Checked DEC on the actual labelled complex. These host-side compositions
// distinguish chains, cochains and positive metrics and retain interior terms.
// Binary floating arithmetic reports a Stokes residual; it does not certify
// integral homology or replace the exact rational/Lean contracts in paper5.
#include "linarm/dec.hpp"
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace linarm {
class DecSpace {
    struct Data { SimplicialComplex complex; };
    std::shared_ptr<const Data> data_;
public:
    class Cochain {
        friend class DecSpace;
        std::shared_ptr<const Data> owner_;
        int degree_;
        std::vector<double> values_;
        Cochain(std::shared_ptr<const Data> p,int k,std::vector<double> x)
            :owner_(std::move(p)),degree_(k),values_(std::move(x)){}
    public:
        int degree() const {return degree_;}
        const std::vector<double>& values() const {return values_;}
    };
    class Chain {
        friend class DecSpace;
        std::shared_ptr<const Data> owner_;
        int degree_;
        std::vector<double> values_;
        Chain(std::shared_ptr<const Data> p,int k,std::vector<double> x)
            :owner_(std::move(p)),degree_(k),values_(std::move(x)){}
    public:
        int degree() const {return degree_;}
        const std::vector<double>& values() const {return values_;}
    };
    class Metric {
        friend class DecSpace;
        std::shared_ptr<const Data> owner_;
        std::vector<std::vector<double>> weights_;
        Metric(std::shared_ptr<const Data> p,std::vector<std::vector<double>> w)
            :owner_(std::move(p)),weights_(std::move(w)){}
    };
    struct StokesPair {double boundary,interior,residual;};
    struct Observation {double representative,interior,total,residual;};

    explicit DecSpace(SimplicialComplex c):data_(std::make_shared<Data>(Data{std::move(c)})){}
    const SimplicialComplex& complex() const {return data_->complex;}
    Cochain cochain(int k,std::vector<double> x) const {
        validate(k,x,false);return Cochain(data_,k,std::move(x));
    }
    Chain chain(int k,std::vector<double> x) const {
        validate(k,x,true);return Chain(data_,k,std::move(x));
    }
    Metric positive_metric(std::vector<std::vector<double>> w) const {
        if(w.size()!=static_cast<size_t>(complex().dim()+1))throw std::invalid_argument("DEC metric degree count");
        for(size_t k=0;k<w.size();++k){
            if(w[k].size()!=static_cast<size_t>(complex().count(static_cast<int>(k))))throw std::invalid_argument("DEC metric basis dimensions");
            for(double v:w[k])if(!(v>0)||!std::isfinite(v)||!std::isfinite(1/v))
                throw std::invalid_argument("DEC Hilbert metric must be finite, positive and invertible");
        }
        return Metric(data_,std::move(w));
    }
    Cochain exterior(const Cochain& a) const {
        own(a.owner_);const auto B=complex().boundary(a.degree_+1);
        std::vector<double> y(static_cast<size_t>(B.cols),0);
        for(int j=0;j<B.cols;++j)for(auto [i,sign]:B.col[j])y[j]+=sign*a.values_[i];
        return cochain(a.degree_+1,std::move(y));
    }
    Chain boundary(const Chain& c) const {
        own(c.owner_);if(c.degree_<0)throw std::invalid_argument("terminal zero chain group");
        const auto B=complex().boundary(c.degree_);
        std::vector<double> y(static_cast<size_t>(B.rows),0);
        for(int j=0;j<B.cols;++j)for(auto [i,sign]:B.col[j])y[i]+=sign*c.values_[j];
        return chain(c.degree_-1,std::move(y));
    }
    double integrate(const Cochain& a,const Chain& c) const {
        own(a.owner_);own(c.owner_);if(a.degree_!=c.degree_)throw std::invalid_argument("chain/cochain degree mismatch");
        return dot(a.values_,c.values_);
    }
    double inner(const Metric& m,const Cochain& a,const Cochain& b) const {
        own(m.owner_);own(a.owner_);own(b.owner_);
        if(a.degree_!=b.degree_)throw std::invalid_argument("metric degree mismatch");
        double result=0;
        for(size_t i=0;i<a.values_.size();++i)result+=weight(m,a.degree_,i)*a.values_[i]*b.values_[i];
        if(!std::isfinite(result))throw std::overflow_error("nonfinite DEC metric pairing");
        return result;
    }
    Cochain codifferential(const Metric& m,const Cochain& a) const {
        own(m.owner_);own(a.owner_);if(a.degree_<=0)throw std::invalid_argument("codifferential requires positive degree");
        const auto B=complex().boundary(a.degree_);
        std::vector<double> y(static_cast<size_t>(B.rows),0);
        for(int j=0;j<B.cols;++j)for(auto [i,sign]:B.col[j])y[i]+=sign*weight(m,a.degree_,j)*a.values_[j];
        for(size_t i=0;i<y.size();++i)y[i]/=weight(m,a.degree_-1,i);
        return cochain(a.degree_-1,std::move(y));
    }
    Cochain laplacian(const Metric& m,const Cochain& a) const {
        own(m.owner_);own(a.owner_);
        auto up=codifferential(m,exterior(a));
        auto y=up.values_;
        if(a.degree_>0){auto down=exterior(codifferential(m,a));for(size_t i=0;i<y.size();++i)y[i]+=down.values_[i];}
        return cochain(a.degree_,std::move(y));
    }
    StokesPair stokes(const Cochain& a,const Chain& c) const {
        const double left=integrate(a,boundary(c)),right=integrate(exterior(a),c);
        return {left,right,left-right};
    }
    Observation observe_filling(const Cochain& a,const Chain& representative,const Chain& filling) const {
        const auto correction=boundary(filling);
        own(representative.owner_);
        if(representative.degree_!=correction.degree_)throw std::invalid_argument("filling degree mismatch");
        auto original=representative.values_;
        for(size_t i=0;i<original.size();++i)original[i]+=correction.values_[i];
        const double base=integrate(a,representative),interior=integrate(exterior(a),filling),total=integrate(a,chain(representative.degree_,std::move(original)));
        return {base,interior,total,total-base-interior};
    }
    Cochain reindex(const Cochain& a) const {
        const auto& old=a.owner_->complex;
        if(old.dim()!=complex().dim())throw std::invalid_argument("different complexes require an explicit chain map");
        for(int k=0;k<=old.dim();++k){
            if(old.count(k)!=complex().count(k))throw std::invalid_argument("different complex bases");
            for(const auto& simplex:old.simplices(k))if(complex().index_of(k,simplex)<0)throw std::invalid_argument("different labelled complexes");
        }
        std::vector<double> y(a.values_.size());
        if(a.degree_<=old.dim())for(int i=0;i<old.count(a.degree_);++i)y[complex().index_of(a.degree_,old.simplices(a.degree_)[i])]=a.values_[i];
        return cochain(a.degree_,std::move(y));
    }
private:
    void own(const std::shared_ptr<const Data>& p) const {if(p!=data_)throw std::invalid_argument("DEC objects belong to different spaces; reindex explicitly");}
    void validate(int k,const std::vector<double>& x,bool is_chain) const {
        if(k<(is_chain?-1:0)||x.size()!=static_cast<size_t>(complex().count(k)))throw std::invalid_argument("DEC degree/basis dimensions");
        for(double v:x)if(!std::isfinite(v))throw std::invalid_argument("nonfinite DEC coefficients");
    }
    static double weight(const Metric& m,int k,size_t i){return m.weights_.at(static_cast<size_t>(k)).at(i);}
    static double dot(const std::vector<double>& a,const std::vector<double>& b){double v=0;for(size_t i=0;i<a.size();++i)v+=a[i]*b[i];if(!std::isfinite(v))throw std::overflow_error("nonfinite DEC integration");return v;}
};
} // namespace linarm
#endif

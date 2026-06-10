#ifndef BSPLINE_HPP
#define BSPLINE_HPP


#include <vector>
#include <iostream>
#include <cstring>
#include <set>
#include <cmath>
#include <memory>
#include <sstream>
using std::vector;
using std::set;
using std::string;
using std::cout;
using std::endl;
using std::shared_ptr;
using std::make_shared;



template<typename T> 
class myPeriodicVector : public vector<T>{
    public:    
        myPeriodicVector(bool periodic = false):
            vector<T>{}, periodic{periodic}{};
        myPeriodicVector(T x, bool periodic = false):
            vector<T>{x},periodic{periodic}{};
        myPeriodicVector(vector<T> x, bool periodic = false ):
            vector<T>{x},periodic{periodic}{};

        T operator [](int i) const {
            if(!periodic){
                return vector<T>::operator[](i);
            }
            else{        
                if (i >= 0 && i < static_cast<int>(this->size())){
                    return vector<T>::operator[](i);
                }
                else if(i >= static_cast<int>(this->size())){
                    int ai = i - this->size();
                    int bi = i+1 - this->size();
                    return (*this)[i-1] + ((*this)[bi] - (*this)[ai]);

                }
                else{

                    int ai = i-1 + this->size();
                    int bi = i + this->size();
                    return (*this)[i+1] - ((*this)[bi] - (*this)[ai]);
                }
            }
        }


        bool getPeriodic() const {
            return periodic;
        }
        void setPeriodic(bool val=true) {
            periodic = val;
        }

    private:
        bool periodic;

};





class myBSpline{

    public:
        myBSpline(const myPeriodicVector< double >& xi, int el, unsigned int order, string name="tmp", bool periodic=false, bool onlyOnXi=false);
        myBSpline(const myPeriodicVector< double >& xi, int el, unsigned int order, string name="tmp", bool periodic=false, double period=std::nan("not set"), bool onlyOnXi=false);
        myBSpline(const double left, const double right, unsigned int order,  string name="tmp", int shift= 0, bool periodic=false, bool onlyOnXi=false);
        myBSpline(const double left, const double right, unsigned int order,  string name="tmp", int shift= 0, bool periodic=false, double period=std::nan("not set"), bool onlyOnXi=false);
        myBSpline(const vector< double >& xi, int el, unsigned int order, string name="tmp", bool periodic=false, bool onlyOnXi=false);
        myBSpline() = delete;
        
        myBSpline(const myBSpline&);
        myBSpline operator=(const myBSpline & val);

        

        double operator()(double val) const;
        vector<double> operator()(const vector<double>& val) const;

        void setOrder(const unsigned int order);
        unsigned int getOrder() const;


        myBSpline Diff() const;
        bool getPeriodic() const{ return periodic;};
        bool getOnlyOnXi() const{ return onlyOnXi;};
        bool getEl() const{ return el;};
        std::string getName() const{ return name;};
        const myPeriodicVector<double>& getXi() const;
        std::string ToString() const;

        const std::shared_ptr<myBSpline> GetInnerA()const {
            return this->innera;
        }
        const std::shared_ptr<myBSpline> GetInnerB()const {
            return this->innerb;
        }

        double GetMax()const {
            return this->max;
        }
        double GetMin()const {
            return this->min;
        }





    private:
        myPeriodicVector<double> xi;

        int el;
        unsigned int order;
        string name;
        double min;     // knot xi[el]
        double min_p1;  // knot xi[el+1]
        double max;     // knot xi[el+order]
        bool periodic;
        double period;
        bool onlyOnXi;  // outside of xi
        bool diff;

        double __diffa = nan("not set");
        double __diffb = nan("not set");
        double __suma = nan("not set");
        double __sumb = nan("not set");

        std::shared_ptr<myBSpline> innera;
        std::shared_ptr<myBSpline> innerb;


        // unsigned int getPeriodicIndex(unsigned int i) const;
        // double getPeriodicDistance(unsigned int istart, unsigned int iend) const;
        // double getPeriodicDistance(unsigned int istart, double x, bool left = false) const;
        // double getXonInterval(double x) const;

        //set<string, double> evalList;


        friend std::ostream& operator << (std::ostream& o, const myBSpline&  b);

        


};

const static shared_ptr<myBSpline> zeroBSpline = make_shared<myBSpline>(std::vector<double>{0, 1}, 0, 0, "zeroBSpline");


#endif

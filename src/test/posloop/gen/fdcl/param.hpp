// Minimal in-memory stub of the (not cloned) fdcl_param submodule.
// Serves values from a map the harness fills; no file parsing.
#ifndef STUB_FDCL_PARAM_HPP
#define STUB_FDCL_PARAM_HPP

#include <time.h>   // clock_gettime / timespec used by control.hpp (upstream got it via fdcl_param)
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>
#include "common_types.hpp"

namespace fdcl
{
class param
{
public:
    static std::map<std::string, std::vector<double> > &store()
    {
        static std::map<std::string, std::vector<double> > s;
        return s;
    }
    bool open(const std::string &) { return true; }
    void close(void) {}

    bool read(const std::string &k, bool &v)   { v = get(k, 1)[0] != 0.0; return true; }
    bool read(const std::string &k, double &v) { v = get(k, 1)[0]; return true; }
    bool read(const std::string &k, Vector3 &v)
    {
        const std::vector<double> &d = get(k, 3);
        for (int i = 0; i < 3; i++) v(i) = d[i];
        return true;
    }
    bool read(const std::string &k, Matrix3 &v)  // row-major, 9 values
    {
        const std::vector<double> &d = get(k, 9);
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) v(i, j) = d[3 * i + j];
        return true;
    }
private:
    const std::vector<double> &get(const std::string &k, size_t n)
    {
        std::map<std::string, std::vector<double> >::iterator it = store().find(k);
        if (it == store().end() || it->second.size() != n)
        {
            std::fprintf(stderr, "param stub: missing/bad key %s\n", k.c_str());
            std::abort();
        }
        return it->second;
    }
};
}
#endif

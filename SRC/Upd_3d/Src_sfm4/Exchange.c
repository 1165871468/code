#include <math.h>
#include "Exchange.h"

static const double grid_tol = 1e-7;  /* dimensionless grid index */

static int exact_or_inside(double *q, int lo, int hi, ExchangeStencil *s)
{
    if (!isfinite(*q) || *q < lo-grid_tol || *q > hi+grid_tol) return -1;
    double k = round(*q);
    if (fabs(*q-k) <= grid_tol) {
        *s = (ExchangeStencil){.first = (int)k, .count = 1, .weight = {1.}};
        return 1;
    }
    return 0;
}

static void weights(double q, int first, int points, ExchangeStencil *s)
{
    s->first = first; s->count = points;
    const double t = q-first;
    for (int j = 0; j < points; j++) {
        double w = 1.;
        for (int k = 0; k < points; k++)
            if (k != j) w *= (t-k)/(j-k);
        s->weight[j] = w;
    }
}

int pml_exchange_stencil(double q, int lo, int hi, int points, ExchangeStencil *s)
{
    if ((points != 2 && points != 4) || hi-lo+1 < points) return 0;
    int exact = exact_or_inside(&q, lo, hi, s);
    if (exact) return exact > 0;
    int first = (int)floor(q) - (points == 4);
    if (first < lo) first = lo;
    if (first > hi-points+1) first = hi-points+1;
    weights(q, first, points, s);
    return 1;
}

int physical_exchange_stencil(double q, int hi, ExchangeStencil *s)
{
    int exact = exact_or_inside(&q, 0, hi, s);
    if (exact) return exact > 0;
    int ix = (int)floor(q);
    /* Retain the established interior stencil and its linear fallback.
       z coincides with a donor row, so only the x weights are needed. */
    if (ix >= 5 && ix < hi+1-5) weights(q, ix-5, 9, s);
    else weights(q, ix, 2, s);
    return 1;
}

double exchange_sample(const ExchangeStencil *s, float **field, int iz)
{
    double value = 0.;
    for (int j = 0; j < s->count; j++)
        if (s->weight[j] != 0.)
            value += s->weight[j]*field[s->first+j][iz];
    return value;
}

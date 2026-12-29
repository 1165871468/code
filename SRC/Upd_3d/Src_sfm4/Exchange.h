#ifndef SFM_EXCHANGE_H
#define SFM_EXCHANGE_H

typedef struct {
    int first, count;
    double weight[9];
} ExchangeStencil;

/* Uniform-grid interpolation at dimensionless coordinate q. All donor indices
 * must lie between the inclusive endpoints lo and hi. */
int pml_exchange_stencil(double q, int lo, int hi, int points, ExchangeStencil *s);
int physical_exchange_stencil(double q, int hi, ExchangeStencil *s);
double exchange_sample(const ExchangeStencil *s, float **field, int iz);

#endif

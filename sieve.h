#ifndef ZIPPER_WHEEL_PUBLIC_SIEVE_H
#define ZIPPER_WHEEL_PUBLIC_SIEVE_H

#include <stdint.h>

typedef struct sieve sieve;

typedef enum {
    SIEVE_OK,
    SIEVE_END,
    SIEVE_NOMEM
} sieve_status;

sieve_status sieve_create(uint64_t limit, sieve **out);
sieve_status sieve_next(sieve *it, uint64_t *prime);
void sieve_destroy(sieve *it);

#endif /* ZIPPER_WHEEL_PUBLIC_SIEVE_H */

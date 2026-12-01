#include <stddef.h>
#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <complex.h>

/* Markers used to bound trace regions of interest */
volatile char MARKER_START, MARKER_END;

int main(int argc, char* argv[])
{

    /* Record marker addresses */
    FILE* marker_fp = fopen(".marker","w");
    assert(marker_fp);
    fprintf(marker_fp, "%llx\n%llx",
        (unsigned long long int) &MARKER_START,
        (unsigned long long int) &MARKER_END );
    fclose(marker_fp);

    if (argc!=3) {
        printf("Usage: ./matMul <matrix_a_file> <matrix_b_file>\n");
        exit(EXIT_FAILURE);
    }

    FILE* matrix_a_fp = fopen(argv[1], "r");
    if (!matrix_a_fp) {
        perror("fopen failed");
        return EXIT_FAILURE;
    }
    size_t n;
    int ret = fscanf(matrix_a_fp, "%ld\n", &n);
    assert (ret==1);
    complex* a = calloc( n*n, sizeof(complex) );
    for ( size_t i=0; i<n; i++ ) {
        for ( size_t k=0; k<n; k++ ) {
            double real, imag;
            ret = fscanf(matrix_a_fp, "(%lf%lfj) ", &real, &imag);
            assert (ret==2);
            // printf("real=%lf\n",real);
            // printf("imag=%lf\n",imag);
            a[i*n+k] = CMPLX(real, imag);
        }
        ret = fscanf(matrix_a_fp, "\n");
    }
    fclose(matrix_a_fp);

    FILE* matrix_b_fp = fopen(argv[2], "r");
    if (!matrix_b_fp) {
        perror("fopen failed");
        return EXIT_FAILURE;
    }
    size_t m;
    ret = fscanf(matrix_b_fp, "%ld\n", &m);
    assert (ret==1);
    assert( n==m );
    complex* b = calloc( n*n, sizeof(complex) );
    for ( size_t k=0; k<n; k++ ) {
        for ( size_t j=0; j<n; j++ ) {
            double real, imag;
            ret = fscanf(matrix_b_fp, "(%lf%lfj) ", &real, &imag);
            assert (ret==2);
            // printf("real=%lf\n",real);
            // printf("imag=%lf\n",imag);
            b[k*n+j] = CMPLX(real, imag);
        }
        ret = fscanf(matrix_b_fp, "\n");
    }
    fclose(matrix_b_fp);

    complex* c = calloc( n*n, sizeof(complex) );
    MARKER_START = 211;

    // jki
   if(n<4)
   {
    for(size_t x = 0; x<n; x++)
    {
         for(size_t y = 0; y<n; y++)
         {
            complex sum = 0;
            for(size_t z = 0; z<n; z++)
            {
                sum+=a[x*n + z] * b[z*n + y];
            }
            c[x*n + y] = sum;
         }

    }
    goto end;

   }
    size_t i_end = (n/2)*2;
    size_t j_end = (n/2)*2;
    for(size_t i = 0; i<i_end; i+=2)
    {
        for(size_t j = 0; j<j_end; j+=2)
        {
            complex x00 =0, x01 = 0, x10 = 0, x11 = 0;
            for(size_t k = 0; k<n; k++)
            {
                complex a0 = a[i*n + k];
                complex a1 = a[(i+1)*n + k];
                complex b0 = b[k*n + j];
                complex b1 = b[k*n + j + 1];
                x00 += a0 * b0;
                x01 += a0 * b1;
                x10 += a1 * b0;
                x11 += a1 * b1;
            }
            c[i*n + j] = x00;
            c[i*n + j + 1] = x01;
            c[(i+1)*n + j] = x10;
            c[(i+1)*n + j + 1] = x11;
            }
            if(j_end < n)
            {
                size_t j = j_end;
                complex x0 =0, x1 = 0;
                for(size_t k = 0; k<n; k++)
                {
                    complex t = b[k*n + j];
                    x0 += a[i*n +k]*t;
                    x1 += a[(i+1)*n + k]*t;
                }
            c[i*n + j] = x0;
            c[(i+1)*n + j]= x1;
            }

        }
         if(i_end < n)
            {
                size_t i = i_end;
                for(size_t j = 0; j<n; j++)
                {
                    complex sum =0;
                    for(size_t k = 0; k<n; k++)
                    {
                        sum+=a[i*n + k] * b[k*n + j];
                    }
                    c[i*n + j] = sum;

                }
            }
end:
    MARKER_END = 211;
    
        
    

    for ( size_t i=0; i<n; i++ ) {
        for ( size_t j=0; j<n; j++ ) {
            if (cimag(c[i*n+j])<0) {
                printf( "(%.12lf%.12lfj) ", creal(c[i*n+j]), cimag(c[i*n+j]) );
            } else {
                printf( "(%.12lf+%.12lfj) ", creal(c[i*n+j]), cimag(c[i*n+j]) );
            }
        }
        printf( "\n" );
    }

    free(c);
    free(b);
    free(a);
    exit(EXIT_SUCCESS);
}

#ifndef	 _readheader_phf2phf_H
#define	 _readheader_phf2phf_H	1
void	read_phf2phf_2D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ); 

void	read_phf2phf_direct_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );

void	read_phf2phf_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );

void	read_phf2phf_direct_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );

void	read_phf2phf_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );
#endif	 /* _readheader_phf2phf_H */

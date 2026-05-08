#ifndef	 _readheader_pipe2phf_H
#define	 _readheader_pipe2phf_H	1

void	read_pipe2phf_2D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a );
void	read_pipe2phf_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *arg );
void	read_pipe2phf_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *arg );
#endif	 /* _readheader_pipe2phf_H */

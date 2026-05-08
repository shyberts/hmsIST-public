#ifndef	 _readheader_pipe2pipe_H
#define	 _readheader_pipe2pipe_H	1

void	read_pipe2pipe_1D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );
void	read_pipe2pipe_2D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );
void	write_pipe2pipe_2D_header( float *fdata, FILE *out_fp );
void	read_pipe2pipe_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );
void	read_pipe2pipe_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );
void	read_pipe2pipe_5D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );

void	read_pipe2pipe_direct_2D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, FILE *deb_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );
void	read_pipe2pipe_direct_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, FILE *deb_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );
void	read_pipe2pipe_direct_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, FILE *deb_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );
#endif	 /* _readheader_pipe2pipe_H */

# Ví dụ 4.3 · Thuật toán Frank–Wolfe một hướng


**Tóm tắt** Tại điểm hiện tại $u_k$, thuật toán tìm đỉnh $z_k$ của hình hộp làm điều kiện nghiệm bị vi phạm nhiều nhất, rồi đi một đoạn về phía đỉnh để thăm dò tại $v_k$. Thông tin $G(v_k)$ dùng để hiệu chỉnh từ $u_k$, sau đó điểm hiệu chỉnh được chiếu về hình hộp để được $u_{k+1}$. Khác Ví dụ 4.1, bài toán ở đây có $n=1000$ chiều và dữ liệu ngẫu nhiên, nên ghi chú dùng các đại lượng tổng hợp (chuẩn, số tọa độ) thay cho từng vectơ.

## Bài toán và dữ liệu chạy

Ta tìm $u^*\in U$ sao cho $\langle G(u^*),x-u^*\rangle\ge0$ với mọi $x\in U$, trong đó

$$
U=[0,1]^n,\qquad G(u)=Mu+q,\qquad M=NN^\top+S+D,\qquad n=1000 .
$$

$N$ có các phần tử i.i.d. $\mathcal N(0,1)$, $S=\tfrac12(R-R^\top)$ là phản đối xứng với $R$ cũng i.i.d. $\mathcal N(0,1)$, và $D=\mathrm{diag}(d_i)$ với $d_i\sim\mathcal U[1,3]$. Sau đó $M$ được chuẩn hóa để $\|M\|_2=10$, và đây là hằng số Lipschitz $L=10$. Nghiệm tham chiếu $u^*=(0.5,\dots,0.5)^\top$ nằm trong phần trong của $U$, và $q=-Mu^*$ để $G(u^*)=0$. Điểm đầu $u_0=(1,\dots,1)^\top$ là một đỉnh của $U$ với $\|u_0-u^*\|=\sqrt n/2\approx15.811388$. Chọn $\gamma_k=1$, dừng khi $\|u_k-u^*\|\le10^{-5}$ (như Bảng 2 của bài báo), tối đa 500 000 vòng.

Phần đối xứng của $M$ vẫn xác định dương nhưng rất nhỏ: trong lần sinh dữ liệu này (numpy, seed 0), trị riêng nhỏ nhất của $\tfrac12(M+M^\top)$ chỉ khoảng $0.0048$. Vì thế $G$ đơn điệu mạnh với hằng số rất nhỏ, còn phần phản đối xứng $S$ tạo hiệu ứng quay, hai yếu tố này góp phần làm cho thuật toán hội tụ chậm.

## Bước 1 · Tìm đỉnh, hướng và mức vi phạm

Tại $u_0$, $G(u_0)=\tfrac12M\mathbf 1$ có $\|G(u_0)\|\approx56.707033$ với các tọa độ nằm trong $[-3.294,\,5.670]$. Vì $U$ là hình hộp nên LMO chọn từng tọa độ độc lập: hệ số $\ge0$ thì chọn cận dưới $0$, hệ số $<0$ thì chọn cận trên $1$. Có **851** tọa độ có hệ số $\ge0$ (đỉnh $z_0$ đi xuống $0$) và **149** tọa độ có hệ số âm (giữ nguyên $1$). Vậy $p_0=z_0-u_0$ có $851$ phần tử bằng $-1$, còn lại bằng $0$, và

$$
\|p_0\|^2=851,\qquad
d_0=-\langle G(u_0),p_0\rangle=\sum_{i:\,G_i(u_0)\ge0}G_i(u_0)\approx1372.5375 .
$$

Vì $d_0>0$ nên $u_0$ chưa là nghiệm và thuật toán tiếp tục. Độ thẳng hàng của hướng này với $-G(u_0)$ là $\dfrac{d_0}{\|G(u_0)\|\,\|p_0\|}\approx0.8297$, tức là hướng Frank–Wolfe lệch khá rõ so với hướng giảm nhanh nhất.

~~~python
field = G(u)                     # Vectơ G(u_k)
z = U.lmo(field)                 # Với Box: where(field >= 0, lo, hi)
p = z - u                        # Hướng từ u tới z
gap = field @ (-p)               # d_k
~~~

## Bước 2 · Chọn cỡ bước để lấy điểm thăm dò

Trên hình hộp, mọi đỉnh $z_k$ nằm trên tia $u_k+\theta p_k$ ở đúng $\theta=1$, nên $\bar\theta_0=1$. Bước theo hằng số Lipschitz là

$$
\theta_0^*=\frac{d_0}{2L\|p_0\|^2}=\frac{1372.5375}{2\cdot10\cdot851}\approx0.080643,\qquad
\hat\theta_0=\min(\bar\theta_0,\theta_0^*)=\theta_0^* .
$$

Điểm thăm dò $v_0=u_0+\hat\theta_0p_0$ có $\|v_0-u^*\|\approx13.671407$. Hệ số $2$ trong mẫu số bảo đảm $\langle G(v_0),p_0\rangle\le-d_0/2<0$, nên bước hiệu chỉnh phía sau luôn xác định tốt.

~~~python
theta = min(1.0, gap / (2 * L * (p @ p)))  # p @ p = ||p||²
v = u + theta * p
~~~

## Bước 3 · Tính delta, chọn gamma, rồi chiếu về hình hộp

Tại điểm thăm dò, $g_0=G(v_0)$ có $\|g_0\|\approx45.925688$ và

$$
\omega_0=\langle g_0,u_0-v_0\rangle\approx89.477771,\qquad
\delta_0=\frac{\omega_0}{\|g_0\|^2}\approx0.042423 .
$$

Với $\gamma_0=1$, điểm hiệu chỉnh là $w_0=u_0-\delta_0g_0$. Phép chiếu về $[0,1]^n$ cắt **121** tọa độ vượt ngoài hình hộp về cận gần nhất, và ta được $u_1$ với $\|u_1-u^*\|\approx14.369718$ (giảm từ $15.811388$).

~~~python
g = G(v)
delta = (g @ (u - v)) / (g @ g)
u_next = np.clip(u - gamma * delta * g, lo, hi)
~~~

Sau đó lặp lại ba bước từ $u_1$.

## Kết quả thực nghiệm

Với $n=1000$, thuật toán đạt ngưỡng sau **26 280 bước**, mất khoảng **17.9 giây** (Python, một lõi CPU), sai số cuối $9.997\times10^{-6}$. Bảng 2 của bài báo (MATLAB, ma trận ngẫu nhiên khác) ghi 26 984 bước, cùng bậc với số ở đây.

![So sánh ba thuật toán trên Ví dụ 4.3](vd43_so_sanh.png)

Trên thang log, đường sai số của Thuật toán 1 giảm nhanh trong vài trăm bước đầu rồi chuyển sang pha tuyến tính với độ dốc nhỏ hơn. Thuật toán 2 và Konnov được so sánh ở hai ghi chú còn lại.

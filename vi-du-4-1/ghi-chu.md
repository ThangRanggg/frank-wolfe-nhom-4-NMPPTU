# Ví dụ 4.1 · Thuật toán Frank–Wolfe một hướng


**Tóm tắt** Tại điểm hiện tại $u_k$, thuật toán tìm đỉnh $z_k$ cho thấy điều kiện nghiệm bị vi phạm nhiều nhất. Nó đi một đoạn về phía đỉnh để thăm dò tại $v_k$, tính $G(v_k)$, rồi dùng thông tin này để hiệu chỉnh từ $u_k$. Sau cùng, nó chiếu điểm đã hiệu chỉnh về miền khả thi để được $u_{k+1}$.

## Bài toán và dữ liệu chạy

Ta tìm $u^*\in U$ sao cho $\langle G(u^*),x-u^*\rangle\ge0$ với mọi $x\in U$. Trong ví dụ,

$$
U=[-1,1]^2,\qquad G(u)=Mu,\qquad
M=\begin{pmatrix}0.001&-40\\40&0.001\end{pmatrix},\qquad
u_0=(0.95,0.80).
$$

Bài báo cho $q=0$, chọn $\gamma_k=1$ và lấy $L=\|M\|_2$. Nghiệm tham chiếu là $u^*=(0,0)$ vì $G(0)=0$. Tiêu chuẩn dừng của **thực nghiệm** là $\|u_k-u^*\|\le10^{-9}$, với tối đa 400 vòng.

## Bước 1 · Tìm đỉnh, hướng và mức vi phạm

Tại $u_0$, ta tính được $G(u_0)=(-31.99905,38.0008)$. Để tìm điểm cho vế trái của điều kiện nghiệm nhỏ nhất, ta chọn $z=(z_1,z_2)\in U$ làm cực tiểu

$$
\langle G(u_0),z\rangle=-31.99905z_1+38.0008z_2.
$$

Hệ số thứ nhất âm, nên chọn cận trên $z_1=1$. Hệ số thứ hai dương, nên chọn cận dưới $z_2=-1$. Hai tọa độ chọn độc lập vì $U$ là hình hộp. Từ đó

$$
z_0=(1,-1),\qquad p_0=z_0-u_0=(0.05,-1.80),
\qquad d_0=-\langle G(u_0),p_0\rangle=70.0013925.
$$

$-d_0$ là giá trị nhỏ nhất của $\langle G(u_0),x-u_0\rangle$ trên $U$. Nếu $d_0=0$, mọi $x$ đều thỏa bất đẳng thức và $u_0$ là nghiệm. Ở đây $d_0>0$, nên thuật toán tiếp tục.

~~~python
field = G(u)                    # Vectơ G(u_k)
z = np.where(field >= 0, lo, hi) # Dấu của từng hệ số quyết định cận
p = z - u                       # Hướng từ u tới z
gap = field @ (-p)               # d_k. Hai vectơ dùng @ để lấy tích vô hướng
~~~

## Bước 2 · Chọn cỡ bước để lấy điểm thăm dò

Đi theo $p_0$ với hệ số $\theta\ge0$ cho điểm $(0.95+0.05\theta,\,0.80-1.80\theta)$. Điều kiện tọa độ đầu không vượt $1$ cho $\theta\le1$. Điều kiện tọa độ sau không xuống dưới $-1$ cũng cho $\theta\le1$. Tại $\theta=1$ ta chạm đỉnh, nên $\bar\theta_0=1$.

**Tính $L$.** Với $h=(a,b)$, hai tích chéo triệt tiêu khi khai triển $\|Mh\|^2$, cho

$$
\|Mh\|^2=(40^2+0.001^2)(a^2+b^2).
$$

Do $G(u)-G(v)=M(u-v)$, hằng số Lipschitz ở đây là $L=\sqrt{40^2+0.001^2}\approx40.0000000125$. Notebook tính bằng `norm(M, 2)`.

**Tính bước thực dùng.** Bước tối đa do biên quyết định là $\bar\theta_0$. Paper còn giới hạn cỡ bước theo mức biến thiên của $G$.

$$
\theta_0^*=\frac{d_0}{2L\|p_0\|^2}\approx0.269859,\qquad
\hat\theta_0=\min(\bar\theta_0,\theta_0^*)\approx0.269859,\qquad
v_0=u_0+\hat\theta_0p_0\approx(0.963493,0.314254).
$$

Hệ số $2$ giúp giữ dấu âm của tích vô hướng theo hướng $p_0$ tại điểm thăm dò. Thật vậy, $\langle G(u_0),p_0\rangle=-d_0$, còn độ thay đổi lớn nhất của tích vô hướng bị chặn bởi $L\hat\theta_0\|p_0\|^2\le d_0/2$. Do đó $\langle G(v_0),p_0\rangle\le-d_0/2<0$.

~~~python
theta = min(1.0, gap / (2 * L * (p @ p)))  # p @ p = ||p||²
v = u + theta * p
~~~

## Bước 3 · Tính delta, chọn gamma, rồi chiếu về hình hộp

Tại điểm thăm dò, $g_0=G(v_0)\approx(-12.569197,38.540032)$. Xét đường thẳng qua $v_0$ và vuông góc với $g_0$. Nếu $w_0=u_0-\delta_0g_0$ là hình chiếu vuông góc của $u_0$ lên đường này thì $\langle g_0,w_0-v_0\rangle=0$. Thay $w_0$ vào cho

$$
\delta_0=\frac{\langle g_0,u_0-v_0\rangle}{\|g_0\|^2}
=\frac{18.890261}{1643.318791}\approx0.01149519.
$$

**$\delta_0$** là hệ số nhân với $g_0$ để xác định điểm chiếu $w_0$. **$\gamma_0$** là tỷ lệ của đoạn $u_0\rightarrow w_0$ mà ta đi trước khi chiếu về $U$, vì $u_0-\gamma_0\delta_0g_0=u_0+\gamma_0(w_0-u_0)$. Chọn $0.5$ thì đi nửa đoạn, $1$ thì tới điểm chiếu, $1.5$ thì đi qua điểm chiếu thêm nửa đoạn.

Trong bài, $\gamma_0=1$, nên điểm hiệu chỉnh là $w_0\approx(1.094485,0.356975)$. Phép chiếu về hình hộp $U$ đưa $1.094485$ về $1$ và giữ tọa độ thứ hai. Vậy $u_1\approx(1,0.356975)$.

~~~python
g = G(v)
delta = (g @ (u - v)) / (g @ g)
u_next = np.clip(u - gamma * delta * g, lo, hi)
~~~

Sau đó lặp lại ba bước từ $u_1$. Notebook đạt ngưỡng sau **256 bước**, sai số $\|u_k-u^*\|\approx9.72\times10^{-10}$.

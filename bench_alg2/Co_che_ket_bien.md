# Vì sao tăng số vòng không giải quyết được mọi trường hợp cản biên?

Phân tích dưới đây xét bản tham chiếu không dùng ngưỡng truy đuổi tuyệt đối, với $L=\gamma=1$, $K=5$, $\tau=0.9$, $\delta=0.001$. Nó mô tả một chế độ cục bộ của thuật toán, không khẳng định mọi điểm đầu đều bị kẹt.

Đặt $s=1-y$. Phép đổi tọa độ $(x,y)\mapsto(x,s)$ bảo toàn khoảng cách và phép chiếu Euclid. Khi đó $A=(0,0)$, $B=(1,0)$, $C=(-0.5,1)$, trường biến thành $G=(-\alpha,1)$ và điểm trên cạnh $CA$ gần $A$ là

$$u_t=(-t/2,t),\qquad t>0.$$

## Chế độ suy giảm bước biên

Khi $t\to0$, hai hướng đầu được chấp nhận trong truy đuổi hướng cho

$$p_{\mathrm{boost}}=(\alpha+2/5,-4/5)+o(1).$$

Hướng thu nhỏ ở vòng trong tiếp theo không cải thiện góc nên bị loại bởi ngưỡng $\delta$. Bước bị chặn tại cạnh $AB$ thỏa

$$\bar\theta_{\mathrm{boost}}=\frac54t+o(t),\qquad
\omega=\langle G,u_t-v_t\rangle=
t\left(1+\frac\alpha2+\frac54\alpha^2\right)+o(t).$$

Trong miền mà điểm hiệu chỉnh còn được chiếu lên cạnh $CA$, khoảng cách biên sau bước cập nhật là

$$t_{k+1}=c(\alpha)t_k+o(t_k),\qquad
c(\alpha)=\frac{2-8\alpha-2\alpha^2-5\alpha^3}{10(1+\alpha^2)}.$$

Với $0<\alpha<\alpha_c\approx0.229317$, trong đó $5\alpha_c^3+2\alpha_c^2+8\alpha_c-2=0$, ta có $0<c(\alpha)<1$. Gần đủ $A$, các nhánh trên được duy trì: phép chiếu vẫn nằm trên $CA$ và $t_k\to0$.

Tuy nhiên, FW gap tại $A$ bằng $\alpha>0$. Vì vậy áp sát biên không đồng nghĩa tiến tới nghiệm $B$. Với $\alpha=0.1$, hệ số co tiệm cận là $c\approx0.116337$; tăng số vòng chỉ làm bước biên nhỏ thêm trong chế độ này.

## Cơ chế chọn lại FW

Với cùng điểm hiện tại,

$$B(p_{\mathrm{boost}})=O(t)\to0,
\qquad B(p_{\mathrm{FW}})\to\frac{\alpha^2}{4}>0.$$

Do đó khi đủ gần vùng kẹt, bản cải tiến chọn FW. Đó là khác biệt về cơ chế: quyết định dựa trên cận giảm có xét bước khả thi, thay vì chờ làm tròn hoặc ngưỡng tuyệt đối tự làm đổi hướng.

Trong code `float64`, ngưỡng truy đuổi và sai số làm tròn có thể phá chế độ trên. Bộ tham chiếu dùng số học Decimal và lưu trực tiếp $s$ để kiểm tra cơ chế toán học; kết quả được báo riêng với lượt chạy thư viện. Những ca không đi vào chế độ kẹt cũng được giữ trong quét 10 bài.
